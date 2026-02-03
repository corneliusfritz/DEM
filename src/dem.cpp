// [[Rcpp::depends(RcppProgress)]]
#include "dem.h"
#include "sufficient_statistics.h"
#include <RcppArmadillo.h>
#include <random>
#include <set>
#include <unordered_map>
#include <progress.hpp>
#include <progress_bar.hpp>
#include <RcppArmadilloExtensions/sample.h>
#include <queue>
#include <utility>

// Return top-K indices by value (descending), sorted by value
arma::uvec topk_heap(const arma::vec& v, arma::uword K) {
  using U = arma::uword;
  using P = std::pair<double,U>;  // (value, index)

  K = std::min<U>(K, v.n_elem);
  auto cmp = [](const P& a, const P& b){ return a.first > b.first; }; // min-heap
  std::priority_queue<P, std::vector<P>, decltype(cmp)> pq(cmp);

  for (U i = 0; i < v.n_elem; ++i) {
    const double val = v[i];
    if (pq.size() < K) pq.emplace(val, i);
    else if (val > pq.top().first) { pq.pop(); pq.emplace(val, i); }
  }
  arma::uvec idx(K);
  for (arma::sword t = K - 1; t >= 0; --t) { idx[t] = pq.top().second; pq.pop(); }
  const double* x = v.memptr();
  std::sort(idx.begin(), idx.end(), [&](U i, U j){ return x[i] > x[j]; });
  return idx;
}


std::vector<ValidateFunction> change_statistics_generate(std::vector<std::string> terms){
  std::vector<ValidateFunction> functions(terms.size());
  // Now we need to find for each term the right formula
  for(unsigned int i = 0; i < terms.size(); i += 1){
    // Add here any additional change statistics
    if(terms.at(i) == "current_interaction") {
      functions.at(i) = stat_current_interaction;
    } else if(terms.at(i) == "general_triangle") {
      functions.at(i) = stat_general_triangle;
    } else if(terms.at(i) == "current_triangle") {
      functions.at(i) = stat_current_triangle;
    } else if(terms.at(i) == "cov_symm") {
      functions.at(i) =  stat_cov_symm;
    } else if(terms.at(i) == "intercept") {
      functions.at(i) =  stat_intercept;
    }  else if(terms.at(i) == "current_common_partner") {
      functions.at(i) = stat_current_common_partner;
    } else if(terms.at(i) == "general_common_partner") {
      functions.at(i) = stat_general_common_partner;
    }  else if(terms.at(i) == "number_interaction") {
      functions.at(i) = stat_number_interaction;
      }
  }
  return(functions);
}


// Function to call all functions in the vector functions and return the changes
arma::uvec compute_changes(unsigned int from,
                           unsigned int to,
                           unsigned int number_event,
                           bool type,
                           Data_DEM &object,
                           std::vector<arma::mat> &data_list,
                           std::vector<std::string> &transformation,
                           std::vector<ValidateFunction> &functions,
                           bool simultaneous_interactions){
  arma::uvec change_stat;
  // Rcpp::Rcout << from<< std::endl;
  // Rcpp::Rcout << to<< std::endl;
  // Rcpp::Rcout << type<< std::endl;
  // The vector starts with one entry that is the pair where an event took place
  arma::uvec all_changes(1, arma::fill::value( object.current_stats.find_from_to(from, to)));
  // Change object.current_stats to indicate that this pair experienced an event
  object.current_stats.set_event(from,to);
  for(unsigned int a = 0; a < (functions.size()); a += 1 ) {
    // +7 should always point towards the first index that relates to the statistics in the object.current_data
    // (see respective description for details on the structure of object.current_data.data,
    //  this number might change there and then as new things are needed)
    // Rcpp::Rcout << a<< std::endl;
    change_stat = functions.at(a)(object,data_list.at(0),from,to,number_event,a+7, transformation.at(a), type);
    // Rcpp::Rcout << "Done"<< std::endl;

    // If this ever becomes too expensive, we could also use the do_call option within R
    all_changes = arma::unique(arma::join_cols(all_changes, change_stat));
    // In the above line we more or less concatenate the vector of changes
  }
  // If simultaneous interactions are not possible, the statistics of the affected pairs change
  if(!simultaneous_interactions){
    all_changes = arma::unique(arma::join_cols(all_changes, object.current_stats.find_from(from),
                                               object.current_stats.find_from(to),
                                               arma::join_cols(object.current_stats.find_to(from),
                                               object.current_stats.find_to(to))));

  }
  return(all_changes);
}

DEM::DEM(arma::mat edgelist_, std::vector<std::string> terms_, unsigned int n_nodes_,bool directed_,bool verbose_,
           std::vector<arma::mat> data_list_, std::vector<std::string> transformations_, bool simultaneous_interactions_):
  data_dem(n_nodes_,terms_.size(), directed_, terms_, data_list_,transformations_){
  data_list = data_list_;

  transformations = transformations_;
  terms = change_statistics_generate(terms_);
  n_nodes = n_nodes_;
  edgelist = edgelist_;
  n_entries = edgelist_.size()/4;
  arma::mat times;
  times = edgelist_.col(0);
  changepoints = arma::conv_to<std::vector<double>>::from(arma::unique(times));
  n_changepoints = changepoints.size();
  if(n_changepoints != times.size()){
    clustered_times = true;
  } else {
    clustered_times = false;
  }
  data_dem.set_changepoints(changepoints);
  directed = directed_;
  verbose = verbose_;
  simultaneous_interactions = simultaneous_interactions_;
}


Rcpp::List DEM::sample_time_varying_baseline(arma::vec time_changepoints,
                                                         arma::vec baseline_0_1,
                                                         arma::vec baseline_1_0,
                                                         unsigned int max_events,
                                                         arma::vec coef_0_1,
                                                         arma::vec coef_1_0,
                                                         arma::vec coef_0_1_popularity ,
                                                         arma::vec coef_1_0_popularity, unsigned int seed = 0){
  Rcpp::List res (time_changepoints.size());
  // It is assumed that the simulation starts at 0 and that all parameters are scaled to be a difference to the first time point
  arma::vec new_vec = arma::vec(1).fill(0.0);
  time_changepoints = arma::join_vert(new_vec, time_changepoints);
  baseline_0_1 = arma::join_vert(new_vec, baseline_0_1);
  baseline_1_0 = arma::join_vert(new_vec, baseline_1_0);
  // This is an indicator whether or not the sample includes popularity parameters
  // bool non_popularity = coef_0_1_popularity.size() == 1;
  arma::vec eff_coef_0_1 = coef_0_1;
  arma::vec eff_coef_1_0= coef_1_0;
  for(int i = 1; i<time_changepoints.size(); i++){
    // If no popularity terms are included, we assume that the first coefficient relates to the intercept
    // eff_coef_0_1.at(0) = coef_0_1.at(0) + baseline_0_1.at(i-1);
    // eff_coef_1_0.at(0) =  coef_1_0.at(0) + baseline_1_0.at(i-1);
    // Rcpp::Rcout << eff_coef_0_1.at(0) << std::endl;
    // Rcpp::Rcout << eff_coef_1_0.at(0) << std::endl;
    coef_0_1.at(0) += baseline_0_1.at(i-1);
    coef_1_0.at(0) += baseline_1_0.at(i-1);
    res.at(i-1) = sample(0, time_changepoints.at(i) - time_changepoints.at(i-1),max_events,
           coef_0_1,coef_1_0,coef_0_1_popularity,coef_1_0_popularity, seed);
    coef_0_1.at(0) -= baseline_0_1.at(i-1);
    coef_1_0.at(0) -= baseline_1_0.at(i-1);
  }
  return(res);
}


arma::mat DEM::sample(unsigned int n_events,double time, unsigned int max_events, arma::vec coef_0_1, arma::vec coef_1_0,
                      arma::vec coef_0_1_popularity , arma::vec coef_1_0_popularity, unsigned int seed = 0){
  // The two coefficient vectors for incidence and duration
  // We assume that both are of the same length and equal 0 if one but
  // not the other is included

  // This is an indicator whether the sample should go on until a specific time is met or until a specific number of events are observed
  bool event_ind = time == 0;
  // This is just a maximal number of events
  if(!event_ind){
    n_events = max_events;
  }
  // Rcpp::Clock clock;
  // Here we save the intensities to have an incidence or duration event
  arma::mat event_mat(n_events, 4);
  arma::vec changing_intensity_0_1, changing_intensity_1_0, intensity_0_1(data_dem.current_stats.data.n_rows) ,
    intensity_1_0(data_dem.current_stats.data.n_rows),
    intensity(data_dem.current_stats.data.n_rows);
  // 7 and +6 should always point towards the first and last-to-first index that relates to the statistics in the data_dem.current_data
  arma::uvec cols_statistics = arma::regspace<arma::uvec>(7 , terms.size() +6);
  arma::uvec currently_interacting(data_dem.current_stats.data.n_rows), currently_noninteracting(data_dem.current_stats.data.n_rows);

  std::mt19937 gen(seed); // Mersenne Twister random generator
  std::uniform_real_distribution<> dist(0.0, 1.0);  // Uniform distribution [0, 1)


  arma::uvec tmp_changes;
  double time_, time_old = 0,from_, to_, type_, tmp_pair_;
  Progress p(n_events, verbose);
  data_dem.initialize_changepoints();

  arma::vec coef_pop_1_0_from, coef_pop_1_0_to;
  arma::vec coef_pop_0_1_from, coef_pop_0_1_to;

  // This is an indicator whether or not the sample includes popularity parameters
  bool non_popularity = coef_0_1_popularity.size() == 1;

  if(!non_popularity){
    coef_pop_0_1_from = coef_0_1_popularity.rows(arma::conv_to<arma::uvec>::from(data_dem.current_stats.data.col(3)-1));
    coef_pop_0_1_to = coef_0_1_popularity.rows(arma::conv_to<arma::uvec>::from(data_dem.current_stats.data.col(4)-1));
    coef_pop_1_0_from = coef_1_0_popularity.rows(arma::conv_to<arma::uvec>::from(data_dem.current_stats.data.col(3)-1));
    coef_pop_1_0_to = coef_1_0_popularity.rows(arma::conv_to<arma::uvec>::from(data_dem.current_stats.data.col(4)-1));
  }
  int m;
  for(m = 0; m<n_events; m++){
    p.increment();
    // 1. Calculate the intensities
    if(m ==0){
      if(!non_popularity) {
        intensity_0_1 = exp(data_dem.current_stats.data.cols(cols_statistics)*coef_0_1 + coef_pop_0_1_from + coef_pop_0_1_to);
        intensity_1_0 = exp(data_dem.current_stats.data.cols(cols_statistics)*coef_1_0   + coef_pop_1_0_from + coef_pop_1_0_to);
      } else {
        intensity_0_1 = exp(data_dem.current_stats.data.cols(cols_statistics)*coef_0_1);
        intensity_1_0 = exp(data_dem.current_stats.data.cols(cols_statistics)*coef_1_0);
      }
    } else {
      if(!non_popularity) {
        changing_intensity_0_1 = exp(data_dem.current_stats.data.submat(tmp_changes,cols_statistics)*coef_0_1 +
          coef_pop_0_1_from.rows(tmp_changes) + coef_pop_0_1_to.rows(tmp_changes));
        changing_intensity_1_0 = exp(data_dem.current_stats.data.submat(tmp_changes,cols_statistics)*coef_1_0   +
          coef_pop_1_0_from.rows(tmp_changes) + coef_pop_1_0_to.rows(tmp_changes));
      } else {
        changing_intensity_0_1 = exp(data_dem.current_stats.data.submat(tmp_changes,cols_statistics)*coef_0_1);
        changing_intensity_1_0 = exp(data_dem.current_stats.data.submat(tmp_changes,cols_statistics)*coef_1_0);
      }
      intensity_0_1.rows(tmp_changes) = changing_intensity_0_1;
      intensity_1_0.rows(tmp_changes) = changing_intensity_1_0;
    }
    // If no simultaneous interaction are possible, all interaction intensities
    // of actors that are in an interaction are not anymore possible
    if(!simultaneous_interactions){
      // Which events are not possible? Where the sum of data_dem.current_stats.data.rows(5,6) is nonzero
      arma::uvec not_possible = arma::find(data_dem.current_stats.data.col(5) + data_dem.current_stats.data.col(6)!= 2);
      intensity_0_1.elem(not_possible) = arma::zeros(not_possible.size());
    }

    // 2. Pick for each pair with status = 0 the intensity_interaction and each pair with status = 1 the intensity_duration
    currently_interacting = data_dem.current_stats.get_currently_interacting();
    currently_noninteracting = data_dem.current_stats.get_currently_noninteracting();
    // // TODO: this can be written more efficiency -> dont get it in each step but append and delete values as they come
    // // Technically only the previous event cahnges from 0_1 to 1_0 or the other way around
    // // For all other options, we would only need to update the intensity for the pairs that were affected (are in tmp_changes)
    // // Some were non interacting and stay that way
    // // Some were interacting and stay that way
    intensity(currently_interacting) = intensity_1_0(currently_interacting);
    intensity(currently_noninteracting) = intensity_0_1(currently_noninteracting);
    // If we observe any values that are not finite, we have a problem and should inspect it
    if(intensity.is_finite() == 0){
      Rcpp::Rcout << "Caution! Some sufficient statistics were infinite ... " << std::endl;
      break;
    }
    // 3. Sample a Exponential-ditributied RV where lambda is sum(intensities) -> This will be the interevent time
    time_ = Rcpp::rexp(1, sum(intensity)).at(0);
    data_dem.add_changepoints(time_ + time_old);
    time_old += time_;

    if(!event_ind){
      if(time_old > time){
        break;
      }
    }
    // 4. Sample from multinomial distribution to determine which event actually occurs
    arma::vec tmp = intensity/sum(intensity);
    // std::vector<double> probs(tmp.begin(), tmp.end());
    double u = dist(gen);
    arma::vec cumulative = arma::cumsum(tmp);
    tmp_pair_ = std::lower_bound(cumulative.begin(), cumulative.end(), u) - cumulative.begin();
    from_ = data_dem.current_stats.data(tmp_pair_, 3);
    to_ = data_dem.current_stats.data(tmp_pair_, 4);
    type_ = 1- data_dem.current_stats.get_status(from_, to_);
    // Add sampled event to the event matrix
    event_mat.row(m) =  {time_old, from_, to_, type_};

    // 5. Update the statistics accordingly (just repeat what was implemented in the preprocess step)
    tmp_changes = compute_changes(from_,to_,m,type_,data_dem, data_list, transformations, terms, simultaneous_interactions);
    if(type_ == 0){
      // If the observed event was an end to an interaction it will be excluded from the current_interactions
      data_dem.current_interactions.exclude_event(from_, to_);
      // Now an interaction between from_ and to_ ends -> set corresponding status to 0
      data_dem.current_stats.set_status(from_, to_, 0);
      // Here implement that the avail values are updated according to the end event -> set avail or from_ and to_ to 1
      if(!simultaneous_interactions){
        data_dem.current_stats.now_avail(from_);
        data_dem.current_stats.now_avail(to_);
      }
    } else {
      // If the observed event was a beginning to an interaction it will be added from the current_interactions and general_interactions
      data_dem.current_interactions.add_event(from_, to_);
      data_dem.general_interactions.add_event(from_, to_);
      // Now an interaction between from_ and to_ begins -> set corresponding status to 1
      data_dem.current_stats.set_status(from_, to_, 1);
      // Here implement that the avail values are updated according to the start event -> set avail or from_ and to_ to 0
      if(!simultaneous_interactions){
        data_dem.current_stats.not_avail(from_);
        data_dem.current_stats.not_avail(to_);
      }
    }
  }
  if(m ==0){
    Rcpp::warning("There are some time slices, where no events were observed.");
    return(event_mat.row(0));
  } else {
    return(event_mat.rows(0,m-1));
  }


}
// arma::mat dem::preprocess_batch(bool reset, unsigned int batch_size){
//   int start = 0;
//   while(start < n_entries -batch_size) {
//     preprocess(false,start,start + batch_size-1 );
//     Rcpp::Rcout <<"Start at ";
//     Rcpp::Rcout << start;
//     Rcpp::Rcout <<" end at ";
//     Rcpp::Rcout << start + batch_size -1<< std::endl;
//     start += batch_size ;
//   }
//   if(start!= n_entries){
//     preprocess(reset,start,n_entries);
//     Rcpp::Rcout <<"Start at ";
//     Rcpp::Rcout << start;
//     Rcpp::Rcout <<" end at ";
//     Rcpp::Rcout << n_entries<< std::endl;
//   }
//   return(preprocessed);
// }

arma::mat DEM::preprocess(bool reset, unsigned int start, unsigned int end, unsigned int train_start = 0){
  arma::mat res;
  if(train_start == 0) {
    if(clustered_times){
      if(end== edgelist.n_rows) {
        res = preprocess_clustered(reset, start, n_changepoints);
      } else {
        res = preprocess_clustered(reset, start, end);
      }
    } else {
      // Rcpp::Rcout <<"Non-clustered times no build ";
      // Rcpp::Rcout <<start;
      // Rcpp::Rcout <<"  ";
      // Rcpp::Rcout <<end;
      res = preprocess_clustered(reset, start, end);
      // res = preprocess_clustered(reset, start, end);
    }
  } else {
    if(clustered_times){
      if(end== edgelist.n_rows) {
        // Rcpp::Rcout <<"Clustered times with build";
        // Rcpp::Rcout <<start;
        // Rcpp::Rcout <<"  ";
        // Rcpp::Rcout <<train_start;
        // Rcpp::Rcout <<"  ";
        // Rcpp::Rcout <<n_changepoints;
        preprocess_build(start, train_start);
        res = preprocess_clustered(reset, train_start, n_changepoints);
      } else {
        // Rcpp::Rcout <<"Clustered times with build (starting not at the beginning)";
        // Rcpp::Rcout <<start;
        // Rcpp::Rcout <<"  ";
        // Rcpp::Rcout <<train_start;
        // Rcpp::Rcout <<"  ";
        // Rcpp::Rcout <<end;

        // Rcpp::Rcout <<" end at ";
        preprocess_build(start, train_start);
        res = preprocess_clustered(reset, train_start, end);
      }

    } else {
      // Rcpp::Rcout <<"Non-clustered times with build ";
      // Rcpp::Rcout <<start;
      // Rcpp::Rcout <<"  ";
      // Rcpp::Rcout <<train_start;
      // Rcpp::Rcout <<"  ";
      // Rcpp::Rcout <<end;

      preprocess_build(start, train_start);
      // Rcpp::Rcout <<"  Building Finished";
      res = preprocess_clustered(reset, train_start, end);
      // res = preprocess_clustered(reset, start, end);
    }
  }

  return(res);
}

void DEM:: preprocess_build(unsigned int start, unsigned int end){
  arma::uvec tmp_changes;
  Progress p(end - start, verbose);
  double time_;
  // If the preprocessing starts at the very beginning, we set the previous time to 0 (in other words, we assume that the data collection starts at 0)
  if(start == 0){
    time_ = 0;
  } else {
    time_ = edgelist.at(start-1,0);
  }
  // data_dem.changepoints>;
  // We go through all events, calculate the changes of it on current_stats, save all the pairs where covariates changed
  for(int i = start; i<end;i++){
    p.increment(); // update progress
    time_ = data_dem.changepoints.at(i);
    // Rcpp::Rcout << "Time"<< std::endl;
    if(i > end){
      break;
    }
    arma::uvec tmp_ind = arma::find(edgelist.col(0) == time_);

    // Rcpp::Rcout << "People"<< std::endl;
    // Rcpp::Rcout << tmp_ind.size()<< std::endl;
    for(int j = 0; j <tmp_ind.size(); j++) {
      unsigned int from_ = (unsigned int) edgelist.at(tmp_ind.at(j),1);
      unsigned int to_ = (unsigned int) edgelist.at(tmp_ind.at(j),2);
      unsigned int type_= (unsigned int) edgelist.at(tmp_ind.at(j),3);
      // If event is of type 3, this indicates that there is an exogenous change to the baseline intensity
      // -> no covariates are changed but all are saved again (only the time changes)
      if(type_ != 3) {
        // Call the function that changes the statistics in current_stats and return the indicators of pairs where statistics change
        tmp_changes = compute_changes(from_,to_,i,type_,data_dem, data_list, transformations, terms, simultaneous_interactions);
      }
      // Update the event histories
      if(type_ == 0){
        // If the observed event was an end to an interaction it will be excluded from the current_interactions
        data_dem.current_interactions.exclude_event(from_, to_);
        // Now an interaction between from_ and to_ ends -> set corresponding status to 0
        data_dem.current_stats.set_status(from_, to_, 0);
        // Here implement that the avail values are updated according to the end event -> set avail or from_ and to_ to 1
        if(!simultaneous_interactions){
          data_dem.current_stats.now_avail(from_);
          data_dem.current_stats.now_avail(to_);
        }
      } else if(type_ == 1){
        // If the observed event was a beginning to an interaction it will be added from the current_interactions and general_interactions
        data_dem.current_interactions.add_event(from_, to_);
        data_dem.general_interactions.add_event(from_, to_);
        // Now an interaction between from_ and to_ begins -> set corresponding status to 1
        data_dem.current_stats.set_status(from_, to_, 1);
        if(!simultaneous_interactions){
          data_dem.current_stats.not_avail(from_);
          data_dem.current_stats.not_avail(to_);
        }
      }
    }
    // Set the boolean variable indicating which event was actually happening back to the starting point (where nothing happened)
    for(int j = 0; j <tmp_ind.size(); j++) {
      unsigned int from_ =  (unsigned int) edgelist.at(tmp_ind.at(j),1);
      unsigned int to_ =  (unsigned int) edgelist.at(tmp_ind.at(j),2);
      data_dem.current_stats.reset_event(from_,to_);
    }
  }
  // Rcpp::Rcout << data_dem.current_stats.data<< std::endl;
}

// Function to get the indices of the k largest values in a vector
// [[Rcpp::export]]
arma::uvec topk_indices(const arma::vec& x, arma::uword k) {
  if (k == 0) return arma::uvec();                  // empty
  arma::uvec ord = arma::sort_index(x, "descend");
  return (k >= x.n_elem) ? ord : ord.head(k);
}

arma::mat DEM::preprocess_clustered(bool reset, unsigned int start, unsigned int end){
  arma::uvec tmp_changes;
  // Function call_R("do_call");
  Function call_R("do_call_full");
  // cols is just a uvec enumerating all columns of the current_stats matrix (needed to copy them in the iterative scheme)
  arma::uvec cols = arma::regspace<arma::uvec>(0,data_dem.current_stats.data.n_cols-1);
  unsigned int n_entries_tmp = end - start;
  // Rcpp::Rcout << "Number of change points" + std::to_string(n_entries_tmp)<< std::endl;
  // We will save the results in a list object with one additional entry (which is the state of everything at the very beginning)
  List res(n_entries_tmp+1);
  double time_;
  // If the preprocessing starts at the very beginning, we set the previous time to 0 (in other words, we assume that the data collection starts at 0)
  if(start == 0){
    time_ = 0;
  } else {
    time_ = edgelist.at(start-1,0);
  }
  // At the beginning, we need the info on the covariates at the very beginning
  if(data_dem.directed){
    arma::vec times(n_nodes*(n_nodes-1));
    times.fill(time_);
    res.at(0) = arma::join_rows(times, data_dem.current_stats.data);
  } else {
    arma::vec times(n_nodes*(n_nodes-1)/2);
    times.fill(time_);
    res.at(0) = arma::join_rows(times, data_dem.current_stats.data);
  }
  Progress p(end - start, verbose);
  arma::uvec all_changes;
  // We go through all events, calculate the changes of it on current_stats, save all the pairs where covariates changed
  for(int i = start; i<end;i++){
    // Rcpp::Rcout << i<< std::endl;
    p.increment(); // update progress
    // Here we now do not iterate over the events but the event times
    time_ =  data_dem.changepoints.at(i);
    arma::uvec tmp_ind = arma::find(edgelist.col(0) == time_);
    // Rcpp::Rcout << tmp_ind<< std::endl;
    for(int j = 0; j <tmp_ind.size(); j++) {
      unsigned int from_ = (unsigned int) edgelist.at(tmp_ind.at(j),1);
      unsigned int to_ = (unsigned int) edgelist.at(tmp_ind.at(j),2);
      unsigned int type_= (unsigned int) edgelist.at(tmp_ind.at(j),3);
      // Rcpp::Rcout << std::to_string(from_) + " "+ std::to_string(to_) + " "+
      //   std::to_string(type_) + " "+ std::to_string(time_)<< std::endl;
      // If event is of type 3, this indicates that there is an exogenous change to the baseline intensity -> no covariates are changed but all are saved again (only the time changes)
      if(type_ == 3) {
        tmp_changes = arma::regspace<arma::uvec>(0,1,data_dem.current_stats.data.n_rows-1);
        all_changes = arma::unique(arma::join_cols(all_changes, tmp_changes));
      } else {
        // Call the function that changes the statistics in current_stats and return the indicators of pairs where statistics change
        tmp_changes = compute_changes(from_,to_,i,type_,data_dem, data_list, transformations, terms, simultaneous_interactions);
        all_changes = arma::unique(arma::join_cols(all_changes, tmp_changes));
      }
      // Update the event histories
      if(type_ == 0){
        // If the observed event was an end to an interaction it will be excluded from the current_interactions
        data_dem.current_interactions.exclude_event(from_, to_);
        // Now an interaction between from_ and to_ ends -> set corresponding status to 0
        data_dem.current_stats.set_status(from_, to_, 0);
        // Here implement that the avail values are updated according to the end event -> set avail or from_ and to_ to 1
        if(!simultaneous_interactions){
          data_dem.current_stats.now_avail(from_);
          data_dem.current_stats.now_avail(to_);
        }
      } else if(type_ == 1){
        // If the observed event was a beginning to an interaction it will be added from the current_interactions and general_interactions
        data_dem.current_interactions.add_event(from_, to_);
        data_dem.general_interactions.add_event(from_, to_);
        // Now an interaction between from_ and to_ begins -> set corresponding status to 1
        data_dem.current_stats.set_status(from_, to_, 1);
        if(!simultaneous_interactions){
          data_dem.current_stats.not_avail(from_);
          data_dem.current_stats.not_avail(to_);
        }
      }
    }
    arma::vec times(all_changes.size(), arma::fill::value( time_));
    // Rcpp::Rcout << all_changes.size()<< std::endl;
    // Rcpp::Rcout << data_dem.current_stats.data.n_rows-1<< std::endl;
    // Rcpp::Rcout << all_changes<< std::endl;
    // Rcpp::Rcout << i - start + 1<< std::endl;
    // Rcpp::Rcout << data_dem.current_stats.data.n_cols<< std::endl;
    // Rcpp::Rcout << data_dem.current_stats.data.n_rows<< std::endl;
    // Rcpp::Rcout <<   arma::join_rows(times,data_dem.current_stats.data.submat(all_changes,cols)) << std::endl;
    //
    res.at(i - start + 1) = arma::join_rows(times,data_dem.current_stats.data.submat(all_changes,cols));
    // Rcpp::Rcout << "B"<< std::endl;

    all_changes.clear();
    for(int j = 0; j <tmp_ind.size(); j++) {
      unsigned int from_ =  (unsigned int) edgelist.at(tmp_ind.at(j),1);
      unsigned int to_ =  (unsigned int) edgelist.at(tmp_ind.at(j),2);
      data_dem.current_stats.reset_event(from_,to_);
    }
    // Rcpp::Rcout << "C"<< std::endl;
  }
  // Only return the rows that were actually used
  // NumericMatrix res_tmp = call_R(res);
  // arma::mat res_final = as<arma::mat>(call_R(res));
  arma::mat res_final = as<arma::mat>(call_R(res,time_));

  //   // Just a small trick to order according to pairs and times simultaneous
  //   arma::uvec indices = sort_index(res_final.col(1) +res_final.col(0)/res_final.n_rows);
  //   res_final = res_final.rows(indices);
  //
  //   // Cut the first entry and replace all zeroes in the resulting matrix with the maximal time (which is time_)
  //   arma::vec time_new =  res_final.submat(1,0,res_final.n_rows-1,0);
  //   time_new.resize(time_new.size()+1);
  //   time_new.replace(0.0,time_);
  //   // Do the same with the event indicator
  //   arma::vec event_new =  res_final.submat(1,3,res_final.n_rows-1,3);
  //   event_new.resize(event_new.size()+1);
  //   res_final.col(3) = event_new;
  //
  //
  //   res_final = arma::join_horiz(time_new,res_final);
  // Find where res_final.col(0) != res_final.col(1) (only those values we need to return)
  // arma::uvec tmp_indicator = arma::find(res_final.col(0) != res_final.col(1));
  // If there is already a preprocessed file available then join them (needed for preprocessing in batches)
  if(preprocessed.n_elem== 0){
    // Rcpp::Rcout << "1."<< std::endl;
    preprocessed = res_final;
  } else {
    preprocessed = arma::join_vert(preprocessed,res_final);
    arma::uvec indices = sort_index(preprocessed.col(1) +preprocessed.col(0)/preprocessed.n_rows);
    preprocessed = preprocessed.rows(indices);
  }
  // We just reinitialize the internal data if needed
  // (this is important, if we first estimate and then want to sample from the beginning
  //  but is not needed if we then want to simulate the next events)

  if(reset){
    data_dem.reinitialize();
  }

  return(preprocessed);
}

//
//
// arma::mat dem::preprocess_nonclustered(bool reset, unsigned int start, unsigned int end){
//   arma::uvec tmp_changes;
//   // Function call_R("do_call");
//   Function call_R("do_call_full");
//   arma::uvec cols = arma::conv_to<arma::uvec>::from(arma::regspace(0,data_dem.current_stats.data.n_cols-1));
//   unsigned int n_entries_tmp = end - start;
//   // We will probably have to think about an alternative if we work with really large event sequences ...
//   List res(n_entries_tmp+1);
//   double time_;
//   // If the preprocessing starts at the very beginning, we set the previous time to 0 (in other words, we assume that the data collection starts at 0)
//   if(start == 0){
//     time_ = 0;
//   } else {
//     time_ = edgelist.at(start-1,0);
//   }
//   // At the beginning, we need the info on the covariates at the very beginning
//   if(data_dem.directed){
//     arma::vec times(n_nodes*(n_nodes-1));
//     times.fill(time_);
//     res.at(0) = arma::join_rows(times, data_dem.current_stats.data);
//   } else {
//     arma::vec times(n_nodes*(n_nodes-1)/2);
//     times.fill(time_);
//     res.at(0) = arma::join_rows(times, data_dem.current_stats.data);
//   }
//
//   Progress p(end - start, verbose);
//   // We go through all events, calculate the changes of it on current_stats, save all the pairs where covariates changed
//   for(int i = start; i<end;i++){
//     p.increment(); // update progress
//     // Rcpp::Rcout << i<< std::endl;
//
//     time_ = edgelist.at(i,0);
//     unsigned int from_ = (unsigned int) edgelist.at(i,1);
//     unsigned int to_ = (unsigned int) edgelist.at(i,2);
//     unsigned int type_= (unsigned int) edgelist.at(i,3);
//     // Rcpp::Rcout << from_ << std::endl;
//     // Rcpp::Rcout << to_ << std::endl;
//     // Rcpp::Rcout << type_ << std::endl;
//
//     // Call the function that changes the statistics in current_stats and return the indicators of pairs where statistics change
//     tmp_changes = compute_changes(from_,to_,i,type_,data_dem, data_list, terms, simultaneous_interactions);
//
//     // Update the event histories
//     if(type_ == 0){
//       // If the observed event was an end to an interaction it will be excluded from the current_interactions
//       data_dem.current_interactions.exclude_event(from_, to_);
//       // Now an interaction between from_ and to_ ends -> set corresponding status to 0
//       data_dem.current_stats.set_status(from_, to_, 0);
//       // Here implement that the avail values are updated according to the end event -> set avail or from_ and to_ to 1
//       if(!simultaneous_interactions){
//         data_dem.current_stats.now_avail(from_);
//         data_dem.current_stats.now_avail(to_);
//       }
//     } else {
//       // If the observed event was a beginning to an interaction it will be added from the current_interactions and general_interactions
//       data_dem.current_interactions.add_event(from_, to_);
//       data_dem.general_interactions.add_event(from_, to_);
//       // Now an interaction between from_ and to_ begins -> set corresponding status to 1
//       data_dem.current_stats.set_status(from_, to_, 1);
//       if(!simultaneous_interactions){
//         data_dem.current_stats.not_avail(from_);
//         data_dem.current_stats.not_avail(to_);
//       }
//     }
//
//     // rows = arma::conv_to<arma::uvec>::from(tmp_changes);
//     arma::vec times(tmp_changes.size());
//     times.fill(time_);
//     // Rcpp::Rcout << "1."<< std::endl;
//
//     if(tmp_changes.size()>0){
//       res.at(i+1) = arma::join_rows(times,data_dem.current_stats.data.submat(tmp_changes,cols));
//       data_dem.current_stats.reset_event(from_,to_);
//       // Rcpp::Rcout << "3."<< std::endl;
//       // Rcpp::Rcout << i<< std::endl;
//       // Rcpp::Rcout << from_ << std::endl;
//       // Rcpp::Rcout << to_ << std::endl;
//       // Rcpp::Rcout <<  tmp_changes<< std::endl;
//       // data_dem.current_stats.update_last_change(tmp_changes,time_);
//     }
//   }
//   // Rcpp::Rcout << "2."<< std::endl;
//
//   // Only return the rows that were actually used
//   // NumericMatrix res_tmp = call_R(res);
//   // arma::mat res_final = as<arma::mat>(call_R(res));
//   arma::mat res_final = as<arma::mat>(call_R(res,time_));
//   //
//   //   // Just a small trick to order according to pairs and times simultaneous
//   //   arma::uvec indices = sort_index(res_final.col(1) +res_final.col(0)/res_final.n_rows);
//   //   res_final = res_final.rows(indices);
//   //
//   //   // Cut the first entry and replace all zeroes in the resulting matrix with the maximal time (which is time_)
//   //   arma::vec time_new =  res_final.submat(1,0,res_final.n_rows-1,0);
//   //   time_new.resize(time_new.size()+1);
//   //   time_new.replace(0.0,time_);
//   //   // Do the same with the event indicator
//   //   arma::vec event_new =  res_final.submat(1,3,res_final.n_rows-1,3);
//   //   event_new.resize(event_new.size()+1);
//   //   res_final.col(3) = event_new;
//   //
//   //
//   //   res_final = arma::join_horiz(time_new,res_final);
//   // Find where res_final.col(0) != res_final.col(1) (only those values we need to return)
//   // arma::uvec tmp_indicator = arma::find(res_final.col(0) != res_final.col(1));
//   // If there is already a preprocessed file available then join them (needed for preprocessing in batches)
//   if(preprocessed.n_elem== 0){
//     // Rcpp::Rcout << "1."<< std::endl;
//     preprocessed = res_final;
//   } else {
//     preprocessed = arma::join_vert(preprocessed,res_final);
//     arma::uvec indices = sort_index(preprocessed.col(1) +preprocessed.col(0)/preprocessed.n_rows);
//     preprocessed = preprocessed.rows(indices);
//   }
//   // We just reinitialize the internal data if needed
//   // (this is important, if we first estimate and then want to sample from the beginning
//   //  but is not needed if we then want to simulate the next events)
//
//   if(reset){
//     data_dem.reinitialize();
//   }
//
//   return(preprocessed);
// }


//
//
// arma::mat dem::preprocess_alt(bool reset, unsigned int start, unsigned int end){
//   arma::uvec tmp_changes;
//   Function call_R_alt("do_call_full");
//   arma::uvec cols = arma::conv_to<arma::uvec>::from(arma::regspace(0,data_dem.current_stats.data.n_cols-1));
//   unsigned int n_entries_tmp = end - start;
//   // We will probably have to think about an alternative if we work with really large event sequences ...
//   List res(n_entries_tmp+1);
//   double time_;
//   // If the preprocessing starts at the very beginning, we set the previous time to 0 (in other words, we assume that the data collection starts at 0)
//   if(start == 0){
//     time_ = 0;
//   } else {
//     time_ = edgelist.at(start-1,0);
//   }
//   // At the beginning, we need the info on the covariates at the very beginning
//   if(data_dem.directed){
//     arma::vec times(n_nodes*(n_nodes-1));
//     times.fill(time_);
//     res.at(0) = arma::join_rows(times, data_dem.current_stats.data);
//   } else {
//     arma::vec times(n_nodes*(n_nodes-1)/2);
//     times.fill(time_);
//     res.at(0) = arma::join_rows(times, data_dem.current_stats.data);
//   }
//
//   Progress p(end - start, verbose);
//   // We go through all events, calculate the changes of it on current_stats, save all the pairs where covariates changed
//   for(int i = start; i<end;i++){
//     p.increment(); // update progress
//     time_ = edgelist.at(i,0);
//
//     unsigned int from_ = edgelist.at(i,1);
//     unsigned int to_ = edgelist.at(i,2);
//     unsigned int type_= edgelist.at(i,3);
//
//     // Call the function that changes the statistics in current_stats and return the indicators of pairs where statistics change
//     tmp_changes = compute_changes(from_,to_,i,type_,data_dem, data_list, terms);
//     // Update the event histories
//     if(type_ == 0){
//       // If the observed event was an end to an interaction it will be excluded from the current_interactions
//       data_dem.current_interactions.exclude_event(from_, to_);
//       // Now an interaction between from_ and to_ ends -> set corresponding status to 0
//       data_dem.current_stats.set_status(from_, to_, 0);
//     } else {
//       // If the observed event was a beginning to an interaction it will be added from the current_interactions and general_interactions
//       data_dem.current_interactions.add_event(from_, to_);
//       data_dem.general_interactions.add_event(from_, to_);
//       // Now an interaction between from_ and to_ begins -> set corresponding status to 1
//       data_dem.current_stats.set_status(from_, to_, 1);
//     }
//
//     // rows = arma::conv_to<arma::uvec>::from(tmp_changes);
//     arma::vec times(tmp_changes.size());
//     times.fill(time_);
//
//     if(tmp_changes.size()>0){
//       res.at(i+1) = arma::join_rows(times,data_dem.current_stats.data.submat(tmp_changes,cols));
//       data_dem.current_stats.reset_event(from_,to_);
//
//       // data_dem.current_stats.update_last_change(tmp_changes,time_);
//     }
//   }
//   // Rcpp::Rcout << "1."<< std::endl;
//
//   // Only return the rows that were actually used
//   // NumericMatrix res_tmp = call_R(res);
//   arma::mat res_final = as<arma::mat>(call_R_alt(res, time_));
//
//   if(preprocessed.n_elem== 0){
//     preprocessed = res_final;
//   } else {
//     preprocessed = arma::join_vert(preprocessed,res_final);
//   }
//   // We just reinitialize the internal data if needed
//   // (is important, if we first estimate and then want to sample from the beginning
//   //  but is not needed if we then want to simulate the next events)
//
//   if(reset){
//     data_dem.reinitialize();
//   }
//
//   return(preprocessed);
// }

Rcpp::List DEM::get_probabilities_per_test_event(arma::vec coef_0_1, arma::vec coef_0_1_popularity,
                                                 arma::vec coef_1_0 , arma::vec coef_1_0_popularity,
                                                 arma::mat test_events, bool simultaneous_interactions, int k){


  // This is an indicator whether the sample should go on until a specific time is met or until a specific number of events are observed
  // This is just a number of events
  unsigned int n_events = test_events.n_rows;
  arma::vec changing_intensity_0_1, changing_intensity_1_0, intensity_0_1(data_dem.current_stats.data.n_rows) ,
  intensity_1_0(data_dem.current_stats.data.n_rows),
  intensity(data_dem.current_stats.data.n_rows);
  // 7 and +6 should always point towards the first and last-to-first index that relates to the statistics in the data_dem.current_data
  arma::uvec cols_statistics = arma::regspace<arma::uvec>(7 , terms.size() +6);
  arma::uvec currently_interacting(data_dem.current_stats.data.n_rows), currently_noninteracting(data_dem.current_stats.data.n_rows);
  arma::uvec tmp_changes;

  double time_;

  arma::vec coef_pop_1_0_from, coef_pop_1_0_to;
  arma::vec coef_pop_0_1_from, coef_pop_0_1_to;
  arma::mat predicted, observed;
  // This is an indicator whether or not the sample includes popularity parameters
  bool non_popularity = coef_0_1_popularity.size() == 1;
  // Here we just get the popularity coefficients for all actors in the data corresponding to the order in the current statistics
  if(!non_popularity){
    coef_pop_0_1_from = coef_0_1_popularity.rows(arma::conv_to<arma::uvec>::from(data_dem.current_stats.data.col(3)-1));
    coef_pop_0_1_to = coef_0_1_popularity.rows(arma::conv_to<arma::uvec>::from(data_dem.current_stats.data.col(4)-1));
    coef_pop_1_0_from = coef_1_0_popularity.rows(arma::conv_to<arma::uvec>::from(data_dem.current_stats.data.col(3)-1));
    coef_pop_1_0_to = coef_1_0_popularity.rows(arma::conv_to<arma::uvec>::from(data_dem.current_stats.data.col(4)-1));
  }
  // Go over each unique time in the test_events
  arma::vec unique_times = arma::unique(test_events.col(0));
  // Rcpp::Rcout << unique_times << std::endl;

  unsigned int to_, from_, type_, pair_;
  Rcpp::List res(unique_times.size());
  arma::uvec ord;
  Progress p(unique_times.size(), verbose);

  for(int m = 0; m<unique_times.size(); m++){
    p.increment();
    // Rcpp::Rcout << m << std::endl;
    time_ =  unique_times.at(m);
    // Rcpp::Rcout << time_ << std::endl;

    // Get the index of the events that are currently predicted
    arma::uvec tmp_ind = arma::find(test_events.col(0) == time_);
    // 1. Calculate the intensities
    // We save some time by only updating the intensities for the pairs where something changed
    // In the beginning we need to start with all of them
    if(m ==0){
      if(!non_popularity) {
        intensity_0_1 = exp(data_dem.current_stats.data.cols(cols_statistics)*coef_0_1 + coef_pop_0_1_from + coef_pop_0_1_to);
        intensity_1_0 = exp(data_dem.current_stats.data.cols(cols_statistics)*coef_1_0   + coef_pop_1_0_from + coef_pop_1_0_to);
      } else {
        intensity_0_1 = exp(data_dem.current_stats.data.cols(cols_statistics)*coef_0_1);
        intensity_1_0 = exp(data_dem.current_stats.data.cols(cols_statistics)*coef_1_0);
      }
    } else {
      if(!non_popularity) {
        changing_intensity_0_1 = exp(data_dem.current_stats.data.submat(tmp_changes,cols_statistics)*coef_0_1 +
          coef_pop_0_1_from.rows(tmp_changes) + coef_pop_0_1_to.rows(tmp_changes));
        changing_intensity_1_0 = exp(data_dem.current_stats.data.submat(tmp_changes,cols_statistics)*coef_1_0 +
          coef_pop_1_0_from.rows(tmp_changes) + coef_pop_1_0_to.rows(tmp_changes));
      } else {
        changing_intensity_0_1 = exp(data_dem.current_stats.data.submat(tmp_changes,cols_statistics)*coef_0_1);
        changing_intensity_1_0 = exp(data_dem.current_stats.data.submat(tmp_changes,cols_statistics)*coef_1_0);
      }
      intensity_0_1.rows(tmp_changes) = changing_intensity_0_1;
      intensity_1_0.rows(tmp_changes) = changing_intensity_1_0;
    }
    // If no simultaneous interaction are possible, all interaction intensities
    // of actors that are in an interaction are not anymore possible
    if(!simultaneous_interactions){
      // Which events are not possible? Where the sum of data_dem.current_stats.data.rows(5,6) is nonzero
      arma::uvec not_possible = arma::find(data_dem.current_stats.data.col(5) + data_dem.current_stats.data.col(6)!= 2);
      intensity_0_1.elem(not_possible) = arma::zeros(not_possible.size());
    }

    // 2. Pick for each pair with status = 0 the intensity_interaction and each pair with status = 1 the intensity_duration
    currently_interacting = data_dem.current_stats.get_currently_interacting();
    currently_noninteracting = data_dem.current_stats.get_currently_noninteracting();
    intensity(currently_interacting) = intensity_1_0(currently_interacting);
    intensity(currently_noninteracting) = intensity_0_1(currently_noninteracting);

    // // TODO: this can be written more efficiency -> dont get it in each step but append and delete values as they come
    // // Technically only the previous event cahnges from 0_1 to 1_0 or the other way around
    // // For all other options, we would only need to update the intensity for the pairs that were affected (are in tmp_changes)
    // // Some were non interacting and stay that way
    // // Some were interacting and stay that way
    // intensity(currently_interacting) = intensity_1_0(currently_interacting);
    // intensity(currently_noninteracting) = intensity_0_1(currently_noninteracting);
    // If we observe any values that are not finite, we have a problem and should inspect it
    if(intensity.is_finite() == 0){
      Rcpp::Rcout << "Caution! Some sufficient statistics were infinite ... " << std::endl;
      break;
    }
    // Get the pairs pertaining to the to k intensities
    // if(m ==1){
    //   ord = arma::sort_index(intensity, "descend");
    //   ord = ord.head(k-1+tmp_ind.size());
    // }
    //
    arma::uword K = k - 1 + tmp_ind.n_elem;
    ord = topk_heap(intensity, K);


    // Rcpp::Rcout << ord << std::endl;
    // data_dem.current_stats.data.;
    predicted = data_dem.current_stats.data.submat(ord, arma::uvec{3u, 4u});
    predicted = arma::join_rows(predicted, intensity.elem(ord));
    // intensity.elem(ord);
    // Rcpp::Rcout << predicted << std::endl;

    // Get the pair of events that interacted
    observed = test_events.submat(tmp_ind, arma::uvec{1u, 2u});
    // Rcpp::Rcout << observed << std::endl;
    res.at(m) = Rcpp::List::create(
      Rcpp::Named("observed")  = observed,
      Rcpp::Named("predicted") = predicted
    );
    // Rcpp::Rcout << "ord" << std::endl;

    // Rcpp::Rcout << tmp_ind << std::endl;
    tmp_changes.reset();

    for(int i =0; i<tmp_ind.size(); i++){
      from_ = test_events.at(tmp_ind.at(i),1);
      to_ =  test_events.at(tmp_ind.at(i),2);
      // unsigned int time_tmp =  test_events.at(tmp_ind.at(i),0);
      // Rcpp::Rcout << "From" << std::endl;
      // Rcpp::Rcout << from_ << std::endl;
      // Rcpp::Rcout << "To" << std::endl;
      // Rcpp::Rcout << to_ << std::endl;
      // Rcpp::Rcout << "Time" << std::endl;
      // Rcpp::Rcout << time_tmp << std::endl;
      pair_ = data_dem.current_stats.find_from_to(from_, to_);
      tmp_changes = arma::join_cols(tmp_changes, arma::uvec{pair_});
      type_= test_events.at(tmp_ind.at(i),3);
      // Is the change a creation? Then we need to exclude the pair id from currently_noninteracting and add it to currently_interacting
      // If it is a dissolution, we need to do the other way round
      if(type_ == 1){
        currently_noninteracting = arma::find(currently_noninteracting != pair_);
        currently_interacting = arma::join_cols(currently_interacting, arma::uvec{pair_});
      } else if(type_ == 0){
        currently_interacting = arma::find(currently_interacting != pair_);
        currently_noninteracting = arma::join_cols(currently_noninteracting, arma::uvec{pair_});
      }

      // Update the statistics accordingly (just repeat what was implemented in the preprocess step)
      tmp_changes.insert_rows(tmp_changes.n_rows,
                              compute_changes(from_,to_,m,type_,data_dem, data_list, transformations, terms, simultaneous_interactions));
      if(type_ == 0){
        // If the observed event was an end to an interaction it will be excluded from the current_interactions
        data_dem.current_interactions.exclude_event(from_, to_);
        // Now an interaction between from_ and to_ ends -> set corresponding status to 0
        data_dem.current_stats.set_status(from_, to_, 0);
        // Here implement that the avail values are updated according to the end event -> set avail or from_ and to_ to 1
        if(!simultaneous_interactions){
          data_dem.current_stats.now_avail(from_);
          data_dem.current_stats.now_avail(to_);
        }

        // currently_interacting = data_dem.current_stats.get_currently_interacting();
        // currently_noninteracting = data_dem.current_stats.get_currently_noninteracting();
      } else {
        // If the observed event was a beginning to an interaction it will be added from the current_interactions and general_interactions
        data_dem.current_interactions.add_event(from_, to_);
        data_dem.general_interactions.add_event(from_, to_);
        // Now an interaction between from_ and to_ begins -> set corresponding status to 1
        data_dem.current_stats.set_status(from_, to_, 1);
        // Here implement that the avail values are updated according to the start event -> set avail or from_ and to_ to 0
        if(!simultaneous_interactions){
          data_dem.current_stats.not_avail(from_);
          data_dem.current_stats.not_avail(to_);
        }
      }
      }
    tmp_changes = arma::unique(tmp_changes);

  }

  return(res);

}



