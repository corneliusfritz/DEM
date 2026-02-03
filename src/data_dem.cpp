#include "data_dem.h"
// #include "sufficient_statistics.h"
// [[Rcpp::depends(RcppProgress)]]
#include <RcppArmadillo.h>


std::vector<arma::mat> eval_at_empty_network(std::vector<std::string> terms,
                                             unsigned int n_nodes,
                                             std::vector<arma::mat> data_list,
                                             std::vector<std::string> transformations){
  std::vector<arma::mat> res(terms.size());
  // For each statistic get the evaluated value at the
  // very beginning of the observed network
  for(unsigned int i = 0; i < terms.size(); i += 1){
    // Add here any additional change statistics
    if(terms.at(i) == "cov_symm") {
      res.at(i) =  data_list.at(i);
    } else if(terms.at(i) == "intercept") {
      res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(1));
    } else if(terms.at(i) == "current_interaction") {
      if(transformations.at(i) == "recip") {
        res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(1));
      } else {
        res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(0));
      }
    } else if(terms.at(i) == "number_interaction") {
      if(transformations.at(i) == "recip") {
        res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(1));
      } else {
        res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(0));
      }
    } else if(terms.at(i) == "general_common_partner") {
      if(transformations.at(i) == "recip") {
        res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(1));
      } else {
        res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(0));
      }
    } else if(terms.at(i) == "current_common_partner") {
      if(transformations.at(i) == "recip") {
        res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(1));
      } else {
        res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(0));
      }
    } else if(terms.at(i) == "general_triangle") {
      if(transformations.at(i) == "recip") {
        res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(1));
      } else {
        res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(0));
      }
    } else if(terms.at(i) == "current_triangle") {
      if(transformations.at(i) == "recip") {
        res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(1));
      } else {
        res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(0));
      }
    } else {
      throw std::invalid_argument("The statistic "+terms.at(i)+" does not exist");
    }
    // else if(terms.at(i) == "general_triangle") {
    //   res.at(i) = arma::mat(n_nodes, n_nodes, arma::fill::value(0));
    // } else if(terms.at(i) == "current_triangle") {
    //   res.at(i) = arma::mat(n_nodes, n_nodes, arma::fill::value(0));
    // } else if(terms.at(i) == "log_general_triangle") {
    //   res.at(i) = arma::mat(n_nodes, n_nodes, arma::fill::value(0));
    // } else if(terms.at(i) == "log_current_triangle") {
    //   res.at(i) = arma::mat(n_nodes, n_nodes, arma::fill::value(0));
    // } else if(terms.at(i) == "recip_general_triangle") {
    //   res.at(i) = arma::mat(n_nodes, n_nodes, arma::fill::value(1));
    // } else if(terms.at(i) == "recip_current_triangle") {
    //   res.at(i) = arma::mat(n_nodes, n_nodes, arma::fill::value(1));
    // } else if(terms.at(i) == "current_common_partner") {
    //   res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(0));
    // } else if(terms.at(i) == "log_current_common_partner") {
    //   res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(0));
    // } else if(terms.at(i) == "general_common_partner") {
    //   res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(0));
    // } else if(terms.at(i) == "log_general_common_partner") {
    //   res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(0));
    // } else if(terms.at(i) == "recip_general_common_partner") {
    //   res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(1));
    // } else if(terms.at(i) == "recip_current_common_partner") {
    //   res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(1));
    // } else if(terms.at(i) == "recip_current_interaction") {
    //   res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(1));
    // } else if(terms.at(i) == "log_current_interaction") {
    //   res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(0));
    // } else if(terms.at(i) == "number_interaction") {
    //   res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(0));
    // } else if(terms.at(i) == "log_number_interaction") {
    //   res.at(i) =  arma::mat(n_nodes, n_nodes, arma::fill::value(0));

  }
  return(res);
}
Data_DEM::Data_DEM(unsigned int n_nodes_, unsigned int n_statistics_, bool directed_,
                     std::vector<std::string> terms_, std::vector<arma::mat> data_list_, std::vector<std::string> transformations_):
  current_stats(n_nodes_,n_statistics_, directed_, eval_at_empty_network(terms_,n_nodes_, data_list_,transformations_)),
  current_interactions(n_nodes_, directed_),
  general_interactions(n_nodes_, directed_) {
  // Rcpp::Rcout << "Data DEM" << std::endl;

  n_nodes = n_nodes_;
  directed = directed_;
  n_statistics = n_statistics_;
  // changepoints = changepoints_;
}
void Data_DEM::reinitialize(){
  current_interactions.clear();
  general_interactions.clear();
  current_stats.clear();
}
void Data_DEM::set_changepoints(std::vector<double> changepoints_) {
  changepoints = changepoints_;
}

void Data_DEM::initialize_changepoints() {
  changepoints = std::vector<double>();
}

void Data_DEM::add_changepoints(double what) {
  changepoints.push_back(what);
}
// // [[Rcpp::export]]
// void trying(arma::mat edgelist_, unsigned int n_nodes_){
//   Data_DEM tmp(edgelist_, n_nodes_);
//   Rcpp::Rcout << tmp.changepoints << std::endl;
//
//   // tmp.nodes;
// }
