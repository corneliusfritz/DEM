#ifndef Hist_Events_H
#define Hist_Events_H

#include <RcppArmadillo.h>
#include <iostream>
class Hist_Events
{
public:
  // Needed for construction is
  // 1. Unsigned number of actors
  // 2. Directed or not?
  Hist_Events(unsigned int, bool);
  // What's saved in the Data_DEM object?
  std::unordered_map< unsigned int, std::set<unsigned int>> events_out;
  std::unordered_map< unsigned int, std::set<unsigned int>> events_in;
  // This is just a set enumerating all nodes needed for some member functions
  std::set<unsigned int> all_nodes;

  int n_nodes;
  bool directed;
  // Give the possibility to add and delete events from the event history
  void add_event(unsigned int,unsigned int);
  void add_events(arma::mat);
  void exclude_event(unsigned int,unsigned int);
  // Method to print the historic events as a matrix (just to check whether the method works ...)
  void print();
  void clear();
  // Have two actors previously interacted?
  bool have_interacted(unsigned int,unsigned int);
  // Get degree (in or out) of specified node
  unsigned int get_degree(unsigned int, std::string);

  // Get common partner (the implemented types are equivalent to the ERGM
  // OTP (i->h->j, outgoing two path), ITP (i<-h<-j,ingoing two path),
  // ISP (i<-h->j, ingoing shared partner), OSP(i->h<-j, outgoing shared partner)) of specified two nodes
  arma::uvec get_common_partners(unsigned int,unsigned int, std::string);
  std::set<unsigned int> get_common_partners_set(unsigned int,unsigned int, std::string);
  // Get the (in- or out-) going partners of a specified node
  arma::uvec get_partners(unsigned int, std::string);
  template<typename T> T get_partners_temp(unsigned int, std::string);

  std::set<unsigned int> get_partners_set(unsigned int, std::string);
  // Get the (in- or out-) going non-partners of a specified node (where there is no connection)
  arma::uvec get_non_partners(unsigned int, std::string);
  std::set<unsigned int> get_non_partners_set(unsigned int, std::string);
protected:
private:
};
#endif // Hist_Events_H

