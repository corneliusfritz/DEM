#pragma once
#include <RcppArmadillo.h>
#include <iostream>
#include "current_stat.h"
#include "hist_events.h"

class Data_DEM
{
public:
  // Needed for construction is
  // 1. Unsigned number of actors
  // 2. Number of statistics
  // 3. Directed or not?
  // 4. String of names of statistics
  // 5. Matrix of exogenous statistics for each term
  // 6. String for each term indicating the employed transformation
  Data_DEM(unsigned int,unsigned int,bool, std::vector<std::string>, std::vector<arma::mat>, std::vector<std::string>);
  // What's saved in the Data_DEM object?
  int n_nodes;
  bool directed;
  Current_Stat current_stats;
  // Current_Stat previous_stats;
  // Info given to the sufficient statistics
  // Which actors are currently connected?
  Hist_Events current_interactions;
  // Which actors have been connected sometimes in the past?
  Hist_Events general_interactions;
  std::vector<double> changepoints;
  int n_statistics;
  // Also the times where changes occur are provided
  void set_changepoints(std::vector<double>);
  void add_changepoints(double);
  void initialize_changepoints();
  // To set everything back to the original value (all current and general statistics to 0)
  void reinitialize();
protected:
private:
};



