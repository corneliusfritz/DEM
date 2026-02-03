#pragma once
#include <RcppArmadillo.h>
#include <iostream>

arma::mat combinations_directed(unsigned int x);
arma::mat combinations_undirected(unsigned int x);

class Current_Stat
{
public:
  // Needed for construction is -> TODO update this!
  // 1. Unsigned number of covariates
  // 2. Unsigned number of actors
  // 3. A matrix with the structure (time = When?, from= Sender of Event, to = Receiver of Event, type = Beginning (1) or Ending (0) of Interaction? )
  Current_Stat(unsigned int, unsigned int, bool, std::vector<arma::mat> );
  // What's saved in the Data_DEM object?
  arma::mat data;
  int n_nodes;
  bool directed;
  // Theoretically, we would here have the option to save a set of currently
  // interacting nodes (indices thereof) in a set so that we don't need to search
  // for the respective values each time (as currently implemented in get_currently_interacting() )
  // Same could be implemented for currently_non_interacting (but atm both isn't)
  std::set<unsigned int> currently_interacting;

  // We define member function that only work on current_stat objects
  // these functions let us find specific row/rows where the from/to nodes are specified
  // (all functions have constant complexity!,
  //  besides the functions where multiple froms/tos are given that scale linearly in the number of froms/tos)
  // All functions are adapted to directed/undirected networks
  arma::uvec find_from(unsigned int);
  arma::mat return_data();
  arma::uvec find_to(unsigned int);
  unsigned int find_from_to(unsigned int,unsigned  int);
  arma::uvec find_froms(arma::uvec);
  arma::uvec find_tos(arma::uvec);
  arma::uvec find_from_tos(arma::uvec, arma::uvec);
  arma::uvec get_currently_interacting();
  arma::uvec get_currently_noninteracting();
  unsigned int get_status(unsigned int, unsigned int);
  // Set the status of pairs to be either 1 (interacting) or 0 (not interacting)
  void set_status(unsigned int, unsigned int, unsigned int);
  // Set which pair is the currently observed event
  void set_event(unsigned int, unsigned int);
  // Set a specific actor to be now available
  void now_avail(unsigned int);
  // Set a specific actor to be now NOT available
  void not_avail(unsigned int);
  // If a pair was observed and set to be the observed event this will reset the event to be zero
  void reset_event(unsigned int, unsigned int);
  // Statistic to set the indicators in arma::umat to the value given in the double argument
  void change_stats(arma::umat,double);
  void set_stats(arma::umat,double);
  void add_stats(arma::umat, double);
  void recip_add_stats(arma::umat, double);
  void log_add_stats(arma::umat, double);

  // void change_stat(int, int,double);
  // void set_stat(int, int,double);
  // Do the same as stats functions, but only for one entry
  void add_stat(int, int, double);
  void recip_add_stat(int, int, double);
  void log_add_stat(int, int, double);
  void set_stat(int, int, double);

  void update_last_change(arma::uvec,double);
  void clear();
protected:
private:
};

