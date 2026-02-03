#include "dem.h"
#include "current_stat.h"

// [[Rcpp::export]]
arma::mat preprocess(arma::mat edgelist, std::vector<std::string> terms,std::vector<arma::mat> data_list, std::vector<std::string> transformations,
                     unsigned int  n_nodes ,bool verbose, bool directed, bool simultaneous_interactions, unsigned int build_time = 0){
  DEM tmp(edgelist, terms, n_nodes,directed,verbose,
          data_list, transformations, simultaneous_interactions);
  return(tmp.preprocess(true,0,edgelist.n_rows, build_time));
}

// [[Rcpp::export]]
double calc_llh_scaled(Rcpp::NumericVector pred,
                                    Rcpp::IntegerVector delta,
                                    Rcpp::IntegerVector pair_id) {
  int n = pred.size();
  if (n == 0) return 0.0;

  double total_llh = 0.0;
  double current_sum_x = 0.0;

  for(int i = 0; i < n; ++i) {
    current_sum_x += pred[i];
    bool is_event = (delta[i] == 1);
    bool is_boundary = (i == n - 1) || (pair_id[i] != pair_id[i + 1]);

    if (is_event || is_boundary) {
      // If the group ends due to a boundary change but no event occurred,
      // the status is 0 (censored). If an event occurred, status is 1.
      int status = delta[i];

      if (current_sum_x > 0) {
        total_llh += status * std::log(current_sum_x) - current_sum_x;
      } else if (status == 1) {
        return -R_PosInf;
      }

      // Reset for the new interval/subject
      current_sum_x = 0.0;
    }
  }

  return total_llh;
}
// [[Rcpp::export]]
arma::uvec find_to(unsigned int to, bool directed, unsigned int n_nodes){
  arma::vec res;
  if(to > n_nodes){
    throw std::invalid_argument("The values that you want to find have to be below " + std::to_string(n_nodes) );
  }

  if(directed){
    if(to == 1){
      res = (n_nodes-1)*arma::regspace(1,n_nodes-1) ;
    } else if (to == n_nodes) {
      res = (n_nodes-1)*arma::regspace(1,n_nodes-1) -1;
    } else {
      res = arma::join_cols((n_nodes-1)*arma::regspace(0,to-2) + to -2, (n_nodes-1)*arma::regspace(to,n_nodes-1) + to -1);
    }
  } else {
    if(to == 1){
    } else if(to == 2){
      res = to -2;
    } else {
      res = to -2 + arma::cumsum(n_nodes - arma::regspace(1,to-2) - 1) ;
      res = arma::join_cols(arma::regspace(to -2,to -2), res);
    }

  }
  return(arma::conv_to<arma::uvec>::from(res));
}

// [[Rcpp::export]]
arma::uvec find_from(unsigned int from, bool directed, unsigned int n_nodes){
  if(from > n_nodes){
    throw std::invalid_argument("The values that you want to find have to be below " + std::to_string(n_nodes) );
  }
  if(directed){
    return(arma::conv_to<arma::uvec>::from(arma::regspace(0,n_nodes-2) + (n_nodes-1)*(from-1)));
  } else {
    if(from == n_nodes){
      arma::uvec res;
      return(res);
    } else {
      return(arma::conv_to<arma::uvec>::from(n_nodes*(from-1) - (from)*(from-1)/2 + arma::regspace(1,n_nodes - from) -1));
    }
  }
}

unsigned int find_from_to(unsigned int from, unsigned int to, bool directed, unsigned int n_nodes){
  if(from == to){
    throw std::invalid_argument("There are no self-loops allowed "
                                  + std::to_string(from) + " to "+
                                    std::to_string(to)+" is thus not possible" );
  }
  if((from > n_nodes) | (to > n_nodes)){
    throw std::invalid_argument("The values that you want to find have to be below " + std::to_string(n_nodes) );
  }
  if(directed){
    if(from>to){
      return((n_nodes-1)*(from-1) + to-1);
    } else {
      return((n_nodes-1)*(from-1) + to-2);
    }

  } else  {
    if(from>to){
      // If the order is swapped -> swap it back
      int tmp = to;
      to = from;
      from = tmp;
    }
    return(n_nodes*(from-1)- (from-1)*(from)/2 + (to-from) -1);
  }
}

// [[Rcpp::export]]
Rcpp::List get_A_B_C_D_E_F_exact(const arma::mat& data, const arma::vec time_slices,
                                 unsigned int n_slices, unsigned int n_nodes) {
  arma::mat res_A(data.n_cols-3,data.n_cols-3, arma::fill::zeros);
  arma::mat res_B(n_nodes,n_nodes, arma::fill::zeros);
  arma::vec res_C(n_slices -1,arma::fill::zeros);
  arma::mat res_D(n_nodes,data.n_cols-3, arma::fill::zeros);
  arma::mat res_E(data.n_cols-3,n_slices -1, arma::fill::zeros);
  arma::mat res_F(n_nodes,n_slices -1, arma::fill::zeros);

  // For each row in the data
  for(int i = 0; i < data.n_rows; i++){
    // Rcpp::Rcout <<i << std::endl;
    res_A += data.at(i,2)*data.submat(i,3,i, data.n_cols-1).t() * data.submat(i,3,i, data.n_cols-1);

    res_B.at(data.at(i,0)-1,data.at(i,0)-1) += data.at(i,2);
    res_B.at(data.at(i,1)-1,data.at(i,1)-1) += data.at(i,2);
    res_B.at(data.at(i,0)-1,data.at(i,1)-1) += data.at(i,2);
    res_B.at(data.at(i,1)-1,data.at(i,0)-1) += data.at(i,2);


    // For each covariate
    for(int j = 0; j < res_D.n_cols; j++){
      res_D.at(data.at(i,0)-1,j) += data.at(i,2)*data.at(i,j+3);
      res_D.at(data.at(i,1)-1,j) += data.at(i,2)*data.at(i,j+3);
      if(time_slices.at(i) != 1){
        res_E.at(j,time_slices.at(i)-2) += data.at(i,2)*data.at(i,j+3);
      }
    }
    if(time_slices.at(i) != 1){
      res_C.at(time_slices.at(i)-2) += data.at(i,2);
      res_F.at(data.at(i,0)-1,time_slices.at(i)-2) += data.at(i,2);
      res_F.at(data.at(i,1)-1,time_slices.at(i)-2) += data.at(i,2);
    }


  }
  return Rcpp::List::create(Rcpp::Named("A_mat") = res_A,
                            Rcpp::Named("B_mat") = res_B,
                            Rcpp::Named("C_mat") = res_C,
                            Rcpp::Named("D_mat") = res_D,
                            Rcpp::Named("E_mat") = res_E,
                            Rcpp::Named("F_mat") = res_F);
}

// [[Rcpp::export]]
Rcpp::List get_A_B_C_exact(const arma::mat& data, int n_nodes) {
  arma::mat res_A(n_nodes,n_nodes, arma::fill::zeros);
  arma::mat res_B(n_nodes,data.n_cols-3, arma::fill::zeros);
  arma::mat res_C(data.n_cols-3,data.n_cols-3, arma::fill::zeros);
  // For each row in the data
  for(int i = 0; i < data.n_rows; i++){
    res_A.at(data.at(i,0)-1,data.at(i,0)-1) += data.at(i,2);
    res_A.at(data.at(i,1)-1,data.at(i,1)-1) += data.at(i,2);
    res_A.at(data.at(i,0)-1,data.at(i,1)-1) += data.at(i,2);
    res_A.at(data.at(i,1)-1,data.at(i,0)-1) += data.at(i,2);

    // For each covariate
    for(int j = 0; j < res_B.n_cols; j++){
      res_B.at(data.at(i,0)-1,j) += data.at(i,2)*data.at(i,j+3);
      res_B.at(data.at(i,1)-1,j) += data.at(i,2)*data.at(i,j+3);
    }
    res_C += data.at(i,2)*data.submat(i,3,i, data.n_cols-1).t() * data.submat(i,3,i, data.n_cols-1);
  }
  return Rcpp::List::create(Rcpp::Named("A") = res_A,
                            Rcpp::Named("B") = res_B,
                            Rcpp::Named("C") = res_C);
}

// [[Rcpp::export]]
Rcpp::List get_A_B_C(const arma::mat& data, int n_nodes) {
  arma::vec res_A(n_nodes, arma::fill::zeros);
  arma::mat res_B(n_nodes,data.n_cols-3, arma::fill::zeros);
  arma::mat res_C(data.n_cols-3,data.n_cols-3, arma::fill::zeros);
  // For each row in the data
  for(int i = 0; i < data.n_rows; i++){
    res_A.at(data.at(i,0)-1) += data.at(i,2);
    res_A.at(data.at(i,1)-1) += data.at(i,2);
    // For each covariate
    for(int j = 0; j < res_B.n_cols; j++){
      res_B.at(data.at(i,0)-1,j) += data.at(i,2)*data.at(i,j+3);
      res_B.at(data.at(i,1)-1,j) += data.at(i,2)*data.at(i,j+3);
    }
    res_C += data.at(i,2)*data.submat(i,3,i, data.n_cols-1).t() * data.submat(i,3,i, data.n_cols-1);
  }
  return Rcpp::List::create(Rcpp::Named("A") = res_A,
                            Rcpp::Named("B") = res_B,
                            Rcpp::Named("C") = res_C);
}
// [[Rcpp::export]]
arma::mat get_data_pop(const arma::mat& data, int n_nodes) {
  arma::mat res = combinations_undirected(n_nodes);
  arma::vec res_obs = arma::zeros<arma::vec>(res.n_rows);
  arma::vec res_pred = arma::zeros<arma::vec>(res.n_rows);
  for(int i = 0; i < data.n_rows; i++){
    // Rcpp::Rcout << i << std::endl;
    unsigned int tmp = find_from_to(data.at(i,0), data.at(i,1), false, n_nodes);
    res_obs.at(tmp) += data.at(i,2);
    res_pred.at(tmp) += data.at(i,3);

  }
  res = arma::join_horiz(res, res_obs,res_pred);
  return res;
}

// [[Rcpp::export]]
arma::mat get_data_time(const arma::mat& data, int n_slices) {
  // arma::mat combined(n_slices);
  arma::vec res = arma::regspace(1, n_slices-1);
  arma::vec res_obs = arma::zeros<arma::vec>(n_slices-1);
  arma::vec res_pred = arma::zeros<arma::vec>(n_slices-1);
  for(int i = 0; i < data.n_rows; i++){
    if(data.at(i,0) != 1){
      res_obs.at(data.at(i,0)-2) += data.at(i,1);
      res_pred.at(data.at(i,0)-2) += data.at(i,2);
    }
  }
  arma::mat res_final = arma::join_horiz(res,res_obs, res_pred);
  return res_final;
}

// Version of the function that is more efficient
// data has the following format (0: time_slice_from, 1:time_slice_to, 2:from, 3:to, 4:pred, 5:obs) for each slice in the data
// [[Rcpp::export]]
arma::mat get_data_time_alt3(const arma::mat& data, int n_slices, arma::vec & changepoints) {
  arma::vec res = arma::regspace(1, n_slices-1);
  arma::vec res_obs = arma::zeros<arma::vec>(n_slices-1);
  arma::vec res_pred = arma::zeros<arma::vec>(n_slices-1);
  double epsilon = 1e-6;

  for(int i = 0; i < data.n_rows; i++){
    // If the end is also in the first slice, we do nothing as the step function starts at 0 by definition
    // and the respective parameter is set to zero
    if(data.at(i,1) != 1.0){
      // If both observations are not in the same slice
      if(data.at(i,0)!= data.at(i,1)){
        // If the from slice is not the very beginning, the integral starts at the respective changepoint
        if(data.at(i,0) != 1.0){
          // This is the first slice, if the from slice is not the very beginning (if it is in the beginning the effect is zero)
          res_pred.at(data.at(i,0)-2.0) += std::abs(changepoints.at(data.at(i,0)-1.0)-data.at(i,2))*data.at(i,4);
        }
        // Does the information span over one entire slice?
        if (std::abs(data.at(i,1) - data.at(i,0)) > epsilon) {
          // Go over each slice and add the respective information
          for (int j = data.at(i,0) +1;j <= data.at(i,1)-1; ++j) {
            res_pred.at(j-2) += std::abs(changepoints.at(j-1)-changepoints.at(j-2))*data.at(i,4);
          }
        }
        // This adds the information at the end
        res_pred.at(data.at(i,1)-2.0) += std::abs(data.at(i,3)-changepoints.at(data.at(i,1)-2))*data.at(i,4);
      } else {
        // This is what we have to do if the from and to slice are the same
        res_pred.at(data.at(i,1)-2.0) += std::abs(data.at(i,3)-data.at(i,2))*data.at(i,4);
      }
      // If the to slice is the very beginning do not count (as the respective parameter is set to zero)
      res_obs.at(data.at(i,1)-2.0) += data.at(i,5);
    }
  }
  arma::mat res_final = arma::join_horiz(res,res_obs, res_pred);
  return res_final;
}

// [[Rcpp::export]]
arma::mat get_data_time_alt(const arma::mat& data, int n_slices, arma::vec& changepoints) {
  arma::vec res = arma::regspace(1, n_slices - 1);
  arma::vec res_obs = arma::zeros<arma::vec>(n_slices - 1);
  arma::vec res_pred = arma::zeros<arma::vec>(n_slices - 1);
  double epsilon = 1e-6;

  for (int i = 0; i < data.n_rows; i++) {
    // Retrieve data values once to avoid repeated indexing
    double slice_start = data.at(i, 0);
    double slice_end = data.at(i, 1);
    double time_start = data.at(i, 2);
    double time_end = data.at(i, 3);
    double weight = data.at(i, 4);
    double observation = data.at(i, 5);

    // Skip if the end is in the first slice, as no action is needed
    if (slice_end != 1.0) {
      if (slice_start != slice_end) {
        // If the from slice is not the very beginning, the integral starts at the respective changepoint
        if (slice_start != 1.0) {
          res_pred.at(slice_start - 2.0) += (changepoints(slice_start - 1.0) - time_start) * weight;
        }

        // If the observation spans over multiple slices, accumulate results
        if (std::abs(slice_end - slice_start) > epsilon) {
          for (int j = slice_start + 1; j <= slice_end - 1; ++j) {
            res_pred.at(j - 2) += (changepoints.at(j-1)-changepoints.at(j-2))* weight;
          }
        }

        // Add information at the end slice
        res_pred.at(slice_end - 2.0) += (time_end - changepoints(slice_end - 2.0)) * weight;
      } else {
        // Handle the case where from and to slice are the same
        res_pred.at(slice_end - 2.0) += (time_end - time_start) * weight;
      }

      // Update the observation vector
      res_obs.at(slice_end - 2.0) += observation;
    }
  }

  // Combine the results into the final matrix
  arma::mat res_final = arma::join_horiz(res, res_obs, res_pred);
  return res_final;
}


// [[Rcpp::export]]
arma::mat get_data_time_alt2(const arma::mat& data, int n_slices, arma::vec & changepoints) {
  // arma::mat combined(n_slices);
  arma::vec res = arma::regspace(1, n_slices-1);
  arma::vec res_obs = arma::zeros<arma::vec>(n_slices-1);
  arma::vec res_pred = arma::zeros<arma::vec>(n_slices-1);
  for(int i = 0; i < data.n_rows; i++){
    Rcpp::Rcout <<i << std::endl;

    // If the end is also in the first slice, we do nothing as the step function starts at 0 by definition
    // and the respective parameter is set to zero
    // Add the information at the very beginning and very end to the respecitve slices
    if(data.at(i,1) != 1.0){
      // If both observations are in the same slice, we only need to take care of the respective parameter
      if(data.at(i,0)!= data.at(i,1)){

        // Rcpp::Rcout <<res_pred.at(0) << std::endl;
        if((data.at(i,0)) !=2.0){
          Rcpp::Rcout <<"A" << std::endl;
          Rcpp::Rcout <<data.at(i,0) << std::endl;

          if(res_pred.at(0) > 0 ){
            Rcpp::Rcout <<"Hello!" << std::endl;
            Rcpp::Rcout <<i << std::endl;
            Rcpp::Rcout <<"This is i" << std::endl;
            break;
          }
          // Rcpp::Rcout <<data.at(i,1) << std::endl;
          res_pred.at(data.at(i,0)-2.0) += (changepoints.at(data.at(i,0)-1)-data.at(i,2))*data.at(i,4);
        }
        Rcpp::Rcout <<res_pred.at(0) << std::endl;
        Rcpp::Rcout <<"Start Second" << std::endl;
        if((data.at(i,1))!=2.0){
          res_pred.at(data.at(i,1)-2.0) += (data.at(i,3)-changepoints.at(data.at(i,1)-2))*data.at(i,4);
        }
        Rcpp::Rcout <<res_pred.at(0) << std::endl;
        Rcpp::Rcout <<"Start partial" << std::endl;

        // Does the information span over one entire slice?
        if(data.at(i,1)-data.at(i,0) > 1){
          // Go over each slice and add the respective information
          for (int j = data.at(i,0)+1;j <= data.at(i,1)-1; ++j) {
            Rcpp::Rcout <<j << std::endl;
            Rcpp::Rcout <<res_pred.at(0) << std::endl;

            if(j !=2){
              res_pred.at(j-2) += (changepoints.at(j-1)-changepoints.at(j-2))*data.at(i,4);
            }
            Rcpp::Rcout <<res_pred.at(0) << std::endl;

          }
        }
      } else {
        if(data.at(i,1) !=2.0){
          res_pred.at(data.at(i,1)-2.0) += (data.at(i,3)-data.at(i,2))*data.at(i,4);
        }

      }
      // If the to slice is the very beginning do not count (as the respective parameter is set to zero)
      res_obs.at(data.at(i,1)-2.0) += data.at(i,5);
    }
  }
  arma::mat res_final = arma::join_horiz(res,res_obs, res_pred);
  return res_final;
}
// [[Rcpp::export]]
double integrate_step_function(const arma::vec& change_points, const arma::vec& values, double from, double to, double from_slice, double to_slice) {
  double integral = 0.0;
  // Integrate between the relevant intervals
  // If the slices are the same
  if(to_slice!= from_slice){
    integral += (change_points[from_slice-1.0]-from)*values[from_slice-1.0];
    // Does the information span over more than two slices?
    if(to_slice-from_slice > 1){
      for (arma::uword i = from_slice+1; i <= to_slice-1; ++i) {
        integral += (change_points[i-1.0]-change_points[i-2.0])*values[i-1.0];
      }
    }
    integral += (to-change_points[to_slice-2.0])*values[to_slice-1.0];
    // Rcpp::Rcout << (to-change_points[to_slice-2])*values[to_slice-1] << std::endl;
  } else {
    integral += (to-from)*values[from_slice-1.0];
  }
  return integral;
}


// [[Rcpp::export]]
arma::mat get_time_offset(const arma::mat& data, arma::vec est_time, arma::vec & changepoints) {
  arma::vec res = arma::vec(data.n_rows);
  for(int i = 0; i < data.n_rows; i++){
    res.at(i) = integrate_step_function(changepoints,est_time, data.at(i,2), data.at(i,3),data.at(i,0),data.at(i,1));
  }
  return res;
}


// [[Rcpp::export]]
double update_single_actor_MM_cpp(int actor, const arma::mat& update_data, const arma::vec& est_pop, int n_nodes) {
  // Extract indices from find_to and find_from
  // Rcpp::Rcout << "E" << std::endl;
  arma::uvec to_indices = find_to(actor, false, n_nodes);
  arma::uvec from_indices = find_from(actor, false, n_nodes);
  // Rcpp::Rcout << "E" << std::endl;
  // Combine indices for subsetting
  arma::uvec combined_indices = join_vert(to_indices, from_indices);

  // Subset the update_data matrix
  arma::mat tmp_data = update_data.rows(combined_indices);
  // Rcpp::Rcout << "E" << std::endl;
  // Calculate the "other" column: from + to - actor
  arma::uvec other = arma::conv_to<arma::uvec>::from(tmp_data.col(0) + tmp_data.col(1) - actor -1);
  // Rcpp::Rcout << other << std::endl;

  // Calculate the log expression
  double obs_sum = sum(tmp_data.col(2));
  double pred_sum = 1e-08 +  sum(tmp_data.col(3) % arma::exp(est_pop.elem(other)));
  // Rcpp::Rcout << "Start with" << std::endl;
  // Rcpp::Rcout << actor << std::endl;
  // Rcpp::Rcout << obs_sum << std::endl;
  // Rcpp::Rcout << pred_sum << std::endl;
  // TODO what happends here when both obs_sum and pred_sum are zero?
  // Rcpp::Rcout << other.max() << std::endl;
  // Return the final log expression
  return log(1e-08 + sqrt(exp(est_pop(actor-1)) * obs_sum / pred_sum));
}


// [[Rcpp::export]]
arma::vec update_pop(const arma::mat& update_data, arma::vec& est_pop, int n_nodes) {
  arma::vec res(est_pop.n_elem);
  for(int i = 1; i<=  n_nodes; i++){
    // Rcpp::Rcout << i << std::endl;
    res.at(i-1) = update_single_actor_MM_cpp(i, update_data, est_pop, n_nodes);
  }
  return res;
}

// [[Rcpp::export]]
double eval_llh_pois(const arma::vec& outcome, const arma::vec& mean){
  double res = 0;
  for(unsigned int i = 0; i < mean.n_elem; i += 1){
    res += outcome.at(i)*log(mean.at(i)) -mean.at(i);
  }
  return res;
}

// Gradient computation
// [[Rcpp::export]]
arma::vec gd_step_halfing(const arma::mat& X,
                                const arma::vec& y,
                                const arma::vec& beta,
                                const arma::vec&  offset,
                                double c) {
  // Rcpp::Rcout << "Start" << std::endl;

  arma::vec mu = exp(X * beta + offset);
  arma::vec gradient = X.t() * (y - mu);
  arma::vec beta_new;
  double llh_old = eval_llh_pois(y, mu);
  // Rcpp::Rcout << "Old" << std::endl;
  // Rcpp::Rcout << llh_old << std::endl;
  // Rcpp::Rcout << "Start" << std::endl;
  double alpha, llh_new;
  arma::vec new_val;
  for(int i = 0; i < 1000; i++){
    alpha = 2/pow(2,i);
    beta_new = beta + alpha*gradient;
    // Rcpp::Rcout << 2/pow(2,i) << std::endl;
    llh_new = eval_llh_pois(y, exp(X * beta_new + offset));
    new_val = c*alpha*gradient.t()*gradient*alpha;
    Rcpp::Rcout << new_val << std::endl;
    if(llh_new > llh_old + new_val.at(0)){
      return(beta_new);
    }
  }
  return(beta);
}

arma::vec gd_stepsize(const arma::mat& X,
                          const arma::vec& y,
                          const arma::vec& beta,
                          const arma::vec&  offset,
                          double stepsize) {
  arma::vec mu = exp(X * beta + offset);
  arma::vec gradient = X.t() * (y - mu)/y.size();
  return(beta + stepsize*gradient);
}


// [[Rcpp::export]]
Rcpp::List gd_estimation(const arma::mat& X,
                          const arma::vec& y,
                          const arma::vec& coef,
                          const arma::vec&  offset,
                          const int & max_iter = 1000,
                          double stepsize = 10.0,
                          const double & tol = 0.001,
                          double c = 0.001) {
  arma::vec beta_new = coef;
  arma::vec beta_old = coef;
  arma::vec llh(max_iter);
  int k = 0;
  for(int i = 0; i < max_iter; i++){
    if(stepsize == 10.0){
      beta_new =  gd_step_halfing(X,y,beta_new,offset, c);
    } else {
      beta_new =  gd_stepsize(X,y,beta_new,offset,stepsize);
    }
    llh.at(i) = eval_llh_pois(y, exp(X * beta_new + offset));
    if(arma::norm(beta_new - beta_old, 2) < tol){
      break;
    } else {
      beta_old = beta_new;
      k ++;
    }
  }
  return Rcpp::List::create(Rcpp::Named("coef") = beta_new,
                            Rcpp::Named("llh") = llh.head(k));
}




// // [[Rcpp::export]]
// void trying(arma::mat edgelist, std::vector<std::string> terms,std::vector<arma::mat> data_list, std::vector<std::string> transformations,
//                      unsigned int  n_nodes ,bool verbose, bool directed, bool simultaneous_interactions, int from, int to){
//   DEM tmp(edgelist, terms, n_nodes,directed,verbose,data_list, simultaneous_interactions,transformations);
//   arma::vec tos(2);
//   tos.at(0) = from;
//   tos.at(1) = to;
//   int alt = tmp.data_dem.current_stats.find_from_to(from, to);
//   int alt2 = tmp.data_dem.current_stats.find_from_to( to, from);
//   // arma::uvec alt3 = tmp.data_dem.current_stats.find_froms(tos);
//   // arma::uvec alt4 = tmp.data_dem.current_stats.find_tos(tos).as_col();
//   // arma::uvec alt_2 = arma::conv_to<arma::uvec>::from( tmp.data_dem.current_stats.find_from(to).as_col());
//   arma::uvec alt_3 = arma::conv_to<arma::uvec>::from( tmp.data_dem.current_stats.find_to(to).as_col());
//   // Rcpp::Rcout <<  tmp.data_dem.current_stats.data.rows(alt_2) << std::endl;
//   Rcpp::Rcout <<  tmp.data_dem.current_stats.data.rows(alt_3) << std::endl;
//   // Rcpp::Rcout << tmp.data_dem.current_stats.data.rows(alt_2) << std::endl;
//   // Rcpp::Rcout << tmp.data_dem.current_stats.data.rows(alt_3) << std::endl;
//
// //
// //   tmp.data_dem.current_stats.set_status(from, to, 1.0);
// //   tmp.data_dem.current_stats.set_status(to, from, 1.0);
//   // Rcpp::Rcout << tmp.data << std::endl;
//   // Rcpp::Rcout << tmp.get_currently_interacting()<< std::endl;
//   // Rcpp::Rcout << tmp.data_dem.current_stats.data.row(alt) << std::endl;
//   // Rcpp::Rcout << tmp.data_dem.current_stats.data.row(alt2) << std::endl;
//   // Rcpp::Rcout << tmp.data_dem.current_stats.data.rows(alt3) << std::endl;
//   // Rcpp::Rcout << tmp.data_dem.current_stats.data.rows(alt4) << std::endl;
// }


// // [[Rcpp::export]]
// arma::mat preprocess_alt(arma::mat edgelist, std::vector<std::string> terms,std::vector<arma::mat> data_list,
//                          unsigned int  n_nodes ,bool verbose,
//                          bool directed, bool alt){
//   dem tmp(edgelist, terms, n_nodes,directed,verbose,data_list);
//   arma::mat res1;
//   if(alt){
//     res1 =tmp.preprocess_alt(true,0,edgelist.n_rows);
//   } else {
//     res1 =tmp.preprocess(true,0,edgelist.n_rows);
//   }
//   // arma::mat res1 = tmp.preprocess(true,0,edgelist.n_rows);
//   return(res1);
// }

// [[Rcpp::export]]
Rcpp::List simulate_from_empty_timevarying(std::vector<std::string> terms,
                                          std::vector<arma::mat> data_list,
                              std::vector<std::string> transformations,
                              unsigned int  n_nodes ,bool verbose, bool directed,
                              arma::vec coef_0_1,arma::vec coef_1_0,
                              arma::vec pop_coef_0_1, arma::vec pop_coef_1_0,
                              arma::vec time_changepoints,
                              arma::vec baseline_0_1,
                              arma::vec baseline_1_0,
                              bool simultaneous_interactions,
                              unsigned int max_events,
                              unsigned int seed = 0){
  arma::mat edgelist(2,4);
  // Rcpp::Rcout << "E" << std::endl;
  // Rcpp::Rcout << edgelist << std::endl;
  DEM tmp(edgelist, terms, n_nodes,directed,verbose, data_list,transformations, simultaneous_interactions);
  // Rcpp::Rcout << "B" << std::endl;
  Rcpp::List res2 = tmp.sample_time_varying_baseline(time_changepoints,baseline_0_1,baseline_1_0,
                                                    max_events,coef_0_1, coef_1_0,pop_coef_0_1, pop_coef_1_0,seed);
  res2.push_back(tmp.data_dem.current_stats.return_data());
  return(res2);
}

// [[Rcpp::export]]
arma::mat simulate_from_empty(std::vector<std::string> terms, std::vector<arma::mat> data_list,
                              std::vector<std::string> transformations,
                              unsigned int  n_nodes ,bool verbose, bool directed,
                              arma::vec coef_0_1,arma::vec coef_1_0,
                              arma::vec pop_coef_0_1, arma::vec pop_coef_1_0,
                              unsigned int n_events, double time,
                              unsigned int max_events, bool simultaneous_interactions,
                              unsigned int seed = 0){
  arma::mat edgelist(2,4);
  // Rcpp::Rcout << "E" << std::endl;
  // Rcpp::Rcout << edgelist << std::endl;
  DEM tmp(edgelist, terms, n_nodes,directed,verbose, data_list,transformations, simultaneous_interactions);
  // Rcpp::Rcout << "B" << std::endl;

  arma::mat res2 = tmp.sample(n_events,time, max_events, coef_0_1, coef_1_0,pop_coef_0_1, pop_coef_1_0,seed);
  return(res2);
}

// [[Rcpp::export]]
Rcpp::List get_probabilities_per_test_event(
    std::vector<std::string> terms, std::vector<arma::mat> data_list,
                              std::vector<std::string> transformations,
                              unsigned int  n_nodes ,
                              bool verbose, bool directed,
                              arma::vec coef_0_1,arma::vec coef_1_0,
                              arma::vec pop_coef_0_1, arma::vec pop_coef_1_0,
                              bool simultaneous_interactions,
                              arma::mat edgelist_train,
                              arma::mat edgelist_test, unsigned int k){
  DEM tmp(edgelist_train, terms, n_nodes,directed,verbose, data_list,transformations, simultaneous_interactions);
  if(verbose){
    Rcpp::Rcout << "Starting Preprocessing" << std::endl;
  }
  // Rcpp::Rcout << max(edgelist_train.col(0)) << std::endl;
  tmp.preprocess_build(0, tmp.changepoints.size());
  if(verbose){
    Rcpp::Rcout << "Starting Predicting the probabilities" << std::endl;
  }
  Rcpp::List res2 = tmp.get_probabilities_per_test_event(coef_0_1, pop_coef_0_1,
                                                         coef_1_0, pop_coef_1_0,
                                                         edgelist_test,
                                                         simultaneous_interactions, k);
  return(res2);
}

