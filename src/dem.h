#pragma once
#include <RcppArmadillo.h>
#include <iostream>
#include <random>
#include <math.h>
#include "data_dem.h"

class DEM
{
public:
  // Needed for construction is
  // 1. A matrix with the structure (time = When?, from= Sender of Event, to = Receiver of Event, type = Beginning (1) or Ending (0) of Interaction? )
  // 2. String of names of statistics
  // 3. Unsigned number of actors
  // 4. Directed or not?
  // 5. Verbose or not?
  // 6. Matrix of exogenous statistics for each term
  // 7. String for each term indicating the employed transformation
  // 8. Simultaneous interactions or not?
  DEM(arma::mat, std::vector<std::string>, unsigned int,bool,bool,std::vector<arma::mat>, std::vector<std::string>, bool);

  // Observed quantities
  bool verbose;
  bool directed;
  bool clustered_times;
  bool simultaneous_interactions;
  // This is a vector of
  using ValidateFunction = arma::uvec(*)(Data_DEM &, arma::mat &, unsigned int &,
                                      unsigned int &,unsigned int &,  unsigned int , std::string, bool);
  std::vector<ValidateFunction> terms;
  arma::mat edgelist;
  unsigned int n_nodes;
  unsigned int n_entries;
  unsigned int n_changepoints;
  // When do changes occur (this might become useful when we have clustered events)
  std::vector<double> changepoints;
  // All important data needed for the preprocessing (previous and general events, current statistics)
  Data_DEM data_dem;
  std::vector<arma::mat> data_list;
  std::vector<std::string> transformations;
  // The processed long format, which we need for estimating
  arma::mat preprocessed;

  // Sampling quantities
  // Where the events are going to be saved
  arma::mat edgelist_sample;


  // Functions
  arma::mat preprocess(bool, unsigned int, unsigned int,  unsigned int);
  void preprocess_build(unsigned int, unsigned int);
  arma::mat preprocess_clustered(bool, unsigned int, unsigned int);
  // arma::mat preprocess_nonclustered(bool, unsigned int, unsigned int);
  // arma::mat preprocess_alt(bool, unsigned int, unsigned int);
  // arma::mat preprocess_batch(bool, unsigned int);
  // Samples from the events int times given two vectors of parameters
  // (for interaction and noninteraction events) and with seed int
  // u int of the number of events, double until specific time,
  // unsigned int max number of events, arma::vec coef_0_1,
  // arma::vec coef_1_0 and then same for popularity
  arma::mat sample(unsigned int, double, unsigned int, arma::vec, arma::vec, arma::vec, arma::vec, unsigned int);
  // Similar to above just that you provide the time varying baseline as two vectors,
  // the first vector says something about the change points (assuming you start at 0)
  // and the second vector says the value of the baseline
  // (actually two since you have one for the 0-1 and one for 1-0)
  Rcpp::List sample_time_varying_baseline(arma::vec,arma::vec,arma::vec, unsigned int, arma::vec, arma::vec, arma::vec, arma::vec,unsigned int);
  // Function that takes nonpopularity, popularity, baseline coefficients for 0_1 and 1_0 model.
  Rcpp::List get_probabilities_per_test_event(arma::vec,arma::vec,arma::vec, arma::vec, arma::mat, bool, int);
protected:
private:
};




