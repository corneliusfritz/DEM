
# pragma once
#include <random>
#include <set>
#include <unordered_map>
#include <RcppArmadillo.h>



// arma::vec eval_at_empty_network(std::vector<std::string> terms, int n_actors){
//   arma::vec res(terms.size());
//   for(unsigned int i = 0; i < terms.size(); i += 1){
//     // Add here any additional change statistics
//     if(terms.at(i) == "current_interaction") {
//       res.at(i) = 0;
//     }
//   }
//   return(res);
// }



template<typename T>
void print_vector(std::vector<T> tmp){
  // std::vector<T>::iterator itr;
  for (std::vector<int>::iterator it = tmp.begin() ; it != tmp.end(); ++it) {
    Rcpp::Rcout << *it << std::endl;
  }
}


//
// // [[Rcpp::export]]
// void trying(arma::mat edgelist_, std::vector<std::string> terms_, unsigned int n_nodes_ ,bool verbose_){
//   DEM tmp(arma::mat edgelist_, std::vector<std::string> terms_, unsigned int n_nodes_ ,bool verbose_);
// }
//
// /*** R
//
//x^x^
//
//
// */
//
//
//
