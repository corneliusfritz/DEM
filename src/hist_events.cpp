#include "hist_events.h"
// [[Rcpp::depends(RcppProgress)]]
#include <RcppArmadillo.h>
#include <Rcpp.h>
#include <RcppArmadillo.h>
//
// void print_set(std::set<unsigned int> tmp){
//   std::set<unsigned int>::iterator itr;
//   for (itr = tmp.begin(); itr != tmp.end(); itr++) {
//     Rcpp::Rcout << *itr << std::endl;
//   }
// }

Hist_Events::Hist_Events(unsigned int n_nodes_, bool directed_) {
  n_nodes = n_nodes_;
  // Rcpp::Rcout << "Hist Events" << std::endl;
  // Instantiate the historical events empty
  directed = directed_;
  if(directed_) {
    for (int i = 1; i <= n_nodes_; i++){
      events_in[i] = std::set<unsigned int>();
      events_out[i] = std::set<unsigned int>();
    }
  } else {
    // For directed interactions, we only need the out-events
    for (int i = 1; i <= n_nodes_; i++){
      events_out[i] = std::set<unsigned int>();
    }
  }
  std::set<unsigned int> all_nodes_;
  for (unsigned int i = 1; i <= n_nodes; ++i)
    all_nodes_.insert(all_nodes_.end(), i);
  all_nodes = all_nodes_;
}

void Hist_Events::add_event(unsigned int from, unsigned int to) {
  if(directed){
    events_in.at(to).insert(from);
    events_out.at(from).insert(to);
  } else {
    // For undirected networks we only fill up events_in (out is vacant)
    events_out.at(to).insert(from);
    events_out.at(from).insert(to);
  }
}
void Hist_Events::clear() {
  if(directed) {
    for (int i = 1; i <= n_nodes; i++){
      events_in[i] = std::set<unsigned int>();
      events_out[i] = std::set<unsigned int>();
    }
  } else {
    // For directed interactions, we only need the out-events
    for (int i = 1; i <= n_nodes; i++){
      events_out[i] = std::set<unsigned int>();
    }
  }
}
void Hist_Events::add_events(arma::mat events) {
  for(int i = 0; i< events.size()/2; i++){
    // Rcpp::Rcout << i  << std::endl;
    // Rcpp::Rcout << events.at(i,0)  << std::endl;
    // Rcpp::Rcout << events.at(i,1)  << std::endl;
    add_event(events.at(i,0), events.at(i,1));
  }
}

void Hist_Events::exclude_event(unsigned int from, unsigned int to) {
  if(directed){
    events_in.at(to).erase(from);
    events_out.at(from).erase(to);
  } else {
    // For undirected networks we only fill up events_out (in is vacant)
    events_out.at(to).erase(from);
    events_out.at(from).erase(to);
  }
}

// This is a function to transform a map to one matrix
arma::mat map_to_mat(std::unordered_map< unsigned int, std::set<unsigned int>> &adj_list,
                     int & n_nodes) {
  arma::mat res(n_nodes,n_nodes);
  res.fill(0);
  arma::mat tmp_row(n_nodes,1);
  Rcpp::NumericVector tmp_vec(n_nodes);
  // Rcpp::Rcout << "i"  << std::endl;

  for (int i = 1; i <= n_nodes; i++){
    // Set the vector to 0
    tmp_row.fill(0);
    // Rcpp::Rcout << i  << std::endl;
    tmp_vec = adj_list.at(i);
    // Go through each row and write the matrix
    for (int j = 0; j < tmp_vec.length() ; j++){
      tmp_row.at(tmp_vec.at(j)-1) = 1;
    }
    res.col(i-1) = tmp_row.as_col();
  }
  return(res);
}

void Hist_Events::print() {
  if(directed){
    Rcpp::Rcout << "Indegree" << std::endl;
    Rcpp::Rcout << map_to_mat(events_in, n_nodes) << std::endl;
    Rcpp::Rcout << "Outdegree" << std::endl;
    Rcpp::Rcout << map_to_mat(events_out, n_nodes) << std::endl;
  } else {
    Rcpp::Rcout << map_to_mat(events_out, n_nodes) << std::endl;
  }

}

bool Hist_Events::have_interacted(unsigned int from, unsigned int to) {
   if(events_out.at(from).count(to)){
     return(true);
   } else {
     return(false);
   }
}

unsigned int Hist_Events::get_degree(unsigned int from, std::string type = "out") {
  if(type == "out"){
    return(events_out.at(from).size());
  } else {
    return(events_in.at(from).size());
  }
}

arma::uvec Hist_Events::get_partners(unsigned int from, std::string type = "out") {
  if(type == "out"){
    std::vector<int> output;
    std::copy(events_out.at(from).begin(), events_out.at(from).end(), std::back_inserter(output));
    return(arma::conv_to<arma::uvec>::from(output));
  } else {
    std::vector<int> output;
    std::copy(events_in.at(from).begin(), events_in.at(from).end(), std::back_inserter(output));
    return(arma::conv_to<arma::uvec>::from(output));
  }
}
std::set<unsigned int> Hist_Events::get_partners_set(unsigned int from, std::string type = "out") {
  if(type == "out"){
    std::set<unsigned int> output;
    output = events_out.at(from);
    return(output);
  } else {
    std::set<unsigned int> output;
    output = events_in.at(from);
    return(output);
  }
}
arma::uvec Hist_Events::get_non_partners(unsigned int from, std::string type = "out") {
  std::set<unsigned int> partners;
  if(type == "out") {
    partners = events_out.at(from);
  } else {
    partners = events_in.at(from);
  }
  std::set<unsigned int> res;
  // Get everyone that is in add_nodes but not partners
  std::set_difference(std::begin(all_nodes),
                      std::end(all_nodes),
                      std::begin(partners),
                      std::end(partners),
                      std::inserter(res, std::begin(res)));
  std::vector<int> output;
  std::copy(res.begin(), res.end(), std::back_inserter(output));
  // arma::vec res_final = arma::conv_to<arma::vec>::from(output);
  return(arma::conv_to<arma::uvec>::from(output));
}

// template<typename T> T Hist_Events::get_partners_temp(unsigned int from, std::string type)
// {
//   std::set<unsigned int> partners;
//   if(type == "out") {
//     partners = events_out.at(from);
//   } else {
//     partners = events_in.at(from);
//   }
//   std::set<unsigned int> res;
//   // Get everyone that is in add_nodes but not partners
//   std::set_difference(std::begin(all_nodes),
//                       std::end(all_nodes),
//                       std::begin(partners),
//                       std::end(partners),
//                       std::inserter(res, std::begin(res)));
//   typeof(T)
//   std::vector<int> output;
//   std::copy(res.begin(), res.end(), std::back_inserter(output));
//   std::copy(events_out.at(from).begin(), events_out.at(from).end(), std::back_inserter(output));
//   return(arma::conv_to<arma::uvec>::from(output));
// }

std::set<unsigned int> Hist_Events::get_non_partners_set(unsigned int from, std::string type = "out") {
  std::set<unsigned int> partners;
  if(type == "out") {
    partners = events_out.at(from);
  } else {
    partners = events_in.at(from);
  }
  std::set<unsigned int> res;
  // Get everyone that is in add_nodes but not partners
  std::set_difference(std::begin(all_nodes),
                      std::end(all_nodes),
                      std::begin(partners),
                      std::end(partners),
                      std::inserter(res, std::begin(res)));
  return(res);
}

arma::uvec Hist_Events::get_common_partners(unsigned int from,unsigned int to, std::string type = "OSP") {
  arma::uvec res;
  if(type == "OTP"){
    std::set<unsigned int> intersect_group;
    std::set_intersection(std::begin(events_out.at(from)),
                          std::end(events_out.at(from)),
                          std::begin(events_in.at(to)),
                          std::end(events_in.at(to)),
                          std::inserter(intersect_group, std::begin(intersect_group)));
    std::vector<int> output;
    std::copy(intersect_group.begin(), intersect_group.end(), std::back_inserter(output));
    res = arma::conv_to<arma::uvec>::from(output);
  } else  if(type == "ISP"){
    std::set<unsigned int> intersect_group;
    std::set_intersection(std::begin(events_in.at(from)),
                          std::end(events_in.at(from)),
                          std::begin(events_in.at(to)),
                          std::end(events_in.at(to)),
                          std::inserter(intersect_group, std::begin(intersect_group)));
    std::vector<int> output;
    std::copy(intersect_group.begin(), intersect_group.end(), std::back_inserter(output));
    res = arma::conv_to<arma::uvec>::from(output);
  }else  if(type == "OSP"){
    std::set<unsigned int> intersect_group;
    std::set_intersection(std::begin(events_out.at(from)),
                          std::end(events_out.at(from)),
                          std::begin(events_out.at(to)),
                          std::end(events_out.at(to)),
                          std::inserter(intersect_group, std::begin(intersect_group)));
    std::vector<int> output;
    std::copy(intersect_group.begin(), intersect_group.end(), std::back_inserter(output));
    res = arma::conv_to<arma::uvec>::from(output);
  }
  else  if(type == "ITP"){
    std::set<unsigned int> intersect_group;
    std::set_intersection(std::begin(events_in.at(from)),
                          std::end(events_in.at(from)),
                          std::begin(events_out.at(to)),
                          std::end(events_out.at(to)),
                          std::inserter(intersect_group, std::begin(intersect_group)));
    std::vector<int> output;
    std::copy(intersect_group.begin(), intersect_group.end(), std::back_inserter(output));
    res = arma::conv_to<arma::uvec>::from(output);
  }
  return(res);
}

std::set<unsigned int> Hist_Events::get_common_partners_set(unsigned int from,unsigned int to, std::string type = "OSP") {
  std::set<unsigned int> res;
  if(type == "OTP"){
    std::set_intersection(std::begin(events_out.at(from)),
                          std::end(events_out.at(from)),
                          std::begin(events_in.at(to)),
                          std::end(events_in.at(to)),
                          std::inserter(res, std::begin(res)));
  } else  if(type == "ISP"){
    std::set_intersection(std::begin(events_in.at(from)),
                          std::end(events_in.at(from)),
                          std::begin(events_in.at(to)),
                          std::end(events_in.at(to)),
                          std::inserter(res, std::begin(res)));
  }else  if(type == "OSP"){
    std::set_intersection(std::begin(events_out.at(from)),
                          std::end(events_out.at(from)),
                          std::begin(events_out.at(to)),
                          std::end(events_out.at(to)),
                          std::inserter(res, std::begin(res)));
  }
  else  if(type == "ITP"){
    std::set_intersection(std::begin(events_in.at(from)),
                          std::end(events_in.at(from)),
                          std::begin(events_out.at(to)),
                          std::end(events_out.at(to)),
                          std::inserter(res, std::begin(res)));
  }
  return(res);
}


// void print_set(std::set<unsigned int> tmp){
//   std::set<unsigned  int>::iterator itr;
//   for (itr = tmp.begin(); itr != tmp.end(); itr++) {
//     Rcpp::Rcout << *itr << std::endl;
//   }
// }

//
//
// // [[Rcpp::export]]
// void trying(arma::mat edgelist_, unsigned int n_nodes_,int from, int to){
//   Hist_Events tmp(n_nodes_, true);
//   tmp.add_events(edgelist_);
//   // Rcpp::Rcout << "Loaded events" << std::endl;
//   // tmp.print();
//   Rcpp::Rcout << "All actors "+ std::to_string(from) << std::endl;
//   print_set(tmp.all_nodes);
//   Rcpp::Rcout << "Loaded events" << std::endl;
//   tmp.print();
//   Rcpp::Rcout << "Out Degree of actor "+ std::to_string(from) << std::endl;
//   Rcpp::Rcout << tmp.get_degree(from) << std::endl;
//   Rcpp::Rcout << "In Degree of actor "+ std::to_string(from) << std::endl;
//   Rcpp::Rcout << tmp.get_degree(from,"in") << std::endl;
//   Rcpp::Rcout << "Out partners of actor "+ std::to_string(from) << std::endl;
//   Rcpp::Rcout << tmp.get_partners(from, "out") << std::endl;
//   Rcpp::Rcout << "In partners of actor "+ std::to_string(from) << std::endl;
//   Rcpp::Rcout << tmp.get_partners(from, "in") << std::endl;
//   Rcpp::Rcout << "In non-partners of actor "+ std::to_string(from) << std::endl;
//   Rcpp::Rcout << tmp.get_non_partners(from, "in") << std::endl;
//
//   Rcpp::Rcout << "OTP partners (i->h->j) of actor "+ std::to_string(from) + " and "+ std::to_string(to)<< std::endl;
//   Rcpp::Rcout << tmp.get_common_partners(from,to, "OTP") << std::endl;
//   Rcpp::Rcout << "ISP partners (i<-h->j) of actor "+ std::to_string(from) + " and "+ std::to_string(to)<< std::endl;
//   Rcpp::Rcout << tmp.get_common_partners(from,to, "ISP") << std::endl;
//   Rcpp::Rcout << "OSP partners (i->h<-j) of actor "+ std::to_string(from) + " and "+ std::to_string(to)<< std::endl;
//   Rcpp::Rcout << tmp.get_common_partners(from,to, "OSP") << std::endl;
//   Rcpp::Rcout << "ITP partners (i<-h<-j) of actor "+ std::to_string(from) + " and "+ std::to_string(to)<< std::endl;
//   Rcpp::Rcout << tmp.get_common_partners(from,to, "ITP") << std::endl;
//   // return(tmp.current_stats);
//   // tmp.nodes;
// }
