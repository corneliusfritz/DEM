// #include <Rcpp.h>
#pragma once
#include <RcppArmadillo.h>
#include <random>
#include <set>
#include <unordered_map>
#include "data_dem.h"


// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;

using ValidateFunction = arma::uvec(*)(Data_DEM &, arma::mat &, unsigned int &,  unsigned int &,unsigned int &,  unsigned int , std::string,  bool);




// Idea of these functions:
//   the argument given to each statistic is the Data_DEM object called object
//   (which includes info an many things .. see Data_DEM.h,
//   we can extend this is more info for the suff. stats if needed)
//   given this information and a specific pair of (from, to) actors (this is where the event takes place)
//   and a Boolean value indicating whether this is a start or end of an event (type = 1; 0 -> 1, type = 0; 1 -> 0)
//   the goal is to change the current_stats attribute according to this new pair
//   the return value of the statistics should be an arma::vec
//   where the entries relate to the positions of the pairs in the current_stats
//   matrix where changes occurred. Additional parameters encompass a numeric value
//   of the number of the event (number_event) and the column relating to the changed
//   statistic in the current_stats.data arma::mat that relates to the corresponding sufficient statistic.
// col_number just indicates the column in object.current_stat.data that relates to the current statistic
// transformation is a string to detail the type of transformation for statistics that can use them
// type just indicates if the change will be 0-1 or 1-0


arma::uvec stat_cov_symm(Data_DEM &object,
                         arma::mat & data,
                         unsigned int &from,
                         unsigned int &to,
                         unsigned int &number_event,
                         unsigned int col_number,
                         std::string transformation,
                         bool type){
  arma::uvec res;
  return(res);
}

arma::uvec stat_intercept(Data_DEM &object,
                          arma::mat & data,
                          unsigned int &from,
                          unsigned int &to,
                          unsigned int &number_event,
                          unsigned int col_number,
                          std::string transformation,
                          bool type){
  arma::uvec res;
  return(res);
}

void print_vector(std::vector<double>  tmp){
  std::vector<double>::iterator itr;
  for (itr = tmp.begin(); itr != tmp.end(); itr++) {
    Rcpp::Rcout << *itr << std::endl;
  }
}


void print_set(std::set<unsigned int> tmp){
  std::set<unsigned  int>::iterator itr;
  for (itr = tmp.begin(); itr != tmp.end(); itr++) {
    Rcout << *itr << std::endl;
  }
}


arma::uvec stat_general_common_partner(Data_DEM &object,
                                           arma::mat & data,
                                           unsigned int &from,
                                           unsigned int &to,
                                           unsigned int &number_event,
                                           unsigned int col_number,
                                           std::string transformation,
                                           bool type){

  arma::uvec res;
  if(type) {
    // For the common partner statistic the count changes for all partners of to and from
    if(!object.general_interactions.have_interacted(from,to)){
      std::set<unsigned int> connection_of_from = object.general_interactions.get_partners_set(from, "out");
      connection_of_from.erase(to);
      std::set<unsigned int> connection_of_to = object.general_interactions.get_partners_set(to, "out");
      connection_of_to.erase(from);
      arma::uvec res1(connection_of_from.size()), res2(connection_of_to.size());
      if(connection_of_from.size()>0) {
        arma::uvec cols(connection_of_from.size(), arma::fill::value(to));
        std::set<unsigned int>::iterator itr;
        int i = 0;
        for (itr = connection_of_from.begin(); itr != connection_of_from.end(); itr++) {
          res1.at(i) =  object.current_stats.find_from_to(*itr, to);
          // object.current_stats.data.at( res1.at(i), col_number) ++;
          i++;
        }
      }
      if(connection_of_to.size()>0) {
        std::set<unsigned int>::iterator itr;
        int i = 0;
        for (itr = connection_of_to.begin(); itr != connection_of_to.end(); itr++) {
          res2.at(i) =  object.current_stats.find_from_to(*itr, from);
          // object.current_stats.data.at( res2.at(i), col_number) ++;
          i++;
        }
      }

      res = arma::join_cols(res1,res2);
      arma::uvec cols(res.size(), arma::fill::value(col_number));
      arma::umat locs = arma::join_horiz(res,cols);
      // arma::uvec eids = sub2ind( size(object.current_stats.data), locs.t() );
      // arma::vec old_values = object.current_stats.data.elem(eids);
      // arma::vec new_values;
      if(transformation == "identity"){
        object.current_stats.add_stats(locs, 1.0);
      } else if (transformation == "log"){
        object.current_stats.log_add_stats(locs, 1.0);
      } else if (transformation == "recip"){
        object.current_stats.recip_add_stats(locs, 1.0);
      } else if (transformation == "bin"){
        object.current_stats.set_stats(locs, 1.0);
      }
    }
  }
  return(res);
}

arma::mat stat_general_common_partner_alt(Data_DEM &object,
                                       arma::mat & data,
                                       unsigned int &from,
                                       unsigned int &to,
                                       unsigned int &number_event,
                                       unsigned int col_number,
                                       std::string transformation,
                                       bool type){

  arma::mat res;
  if(type) {
    // For the common partner statistic the count changes for all partners of to and from
    std::set<unsigned int> connection_of_from = object.general_interactions.get_partners_set(from, "out");
    connection_of_from.erase(to);
    std::set<unsigned int> connection_of_to = object.general_interactions.get_partners_set(to, "out");
    connection_of_to.erase(from);
    arma::uvec res1(connection_of_from.size()), res2(connection_of_to.size());
    if(connection_of_from.size()>0) {
      arma::uvec cols(connection_of_from.size(), arma::fill::value(to));
      std::set<unsigned int>::iterator itr;
      int i = 0;
      for (itr = connection_of_from.begin(); itr != connection_of_from.end(); itr++) {
        res1.at(i) =  object.current_stats.find_from_to(*itr, to);
        // object.current_stats.data.at( res1.at(i), col_number) ++;
        i++;
      }
    }


    if(connection_of_to.size()>0) {
      std::set<unsigned int>::iterator itr;
      int i = 0;
      for (itr = connection_of_to.begin(); itr != connection_of_to.end(); itr++) {
        res2.at(i) =  object.current_stats.find_from_to(*itr, from);
        // object.current_stats.data.at( res2.at(i), col_number) ++;
        i++;
      }
    }

    arma::uvec res_change = arma::join_cols(res1,res2);
    arma::uvec cols(res_change.size(), arma::fill::value(col_number));
    arma::umat locs = arma::join_horiz(res_change,cols);
    arma::uvec eids = sub2ind(size(object.current_stats.data), locs.t() );
    arma::vec old_values = object.current_stats.data.elem(eids);
    arma::vec new_values;
    if(transformation == "identity"){
      new_values = old_values +1;
    } else if (transformation == "log"){
      new_values = log(exp(old_values)+1);
    } else if (transformation == "recip"){
      new_values = pow(pow(old_values,-1)+1,-1); ;
    }
  }
  return(res);
}


arma::uvec stat_current_common_partner(Data_DEM &object,
                                           arma::mat & data,
                                           unsigned int &from,
                                           unsigned int &to,
                                           unsigned int &number_event,
                                           unsigned int col_number,
                                           std::string transformation,
                                           bool type){

  arma::uvec res;
  // For the common partner statistic the count changes for all partners of to and from
  std::set<unsigned int> connection_of_from = object.current_interactions.get_partners_set(from, "out");
  std::set<unsigned int> connection_of_to = object.current_interactions.get_partners_set(to, "out");
  // What to do if the event is an end to an interaction
  if(!type){
    // Implement such that the connection between from and to is not in the connections
    connection_of_from.erase(to);
    connection_of_to.erase(from);
  }
  if(connection_of_from.count(to)){
    Rcout << "There is an error with ";
    Rcout << from << std::endl;
  }
  if(connection_of_to.count(from)){
    Rcout << "There is an error with ";
    Rcout << to << std::endl;
  }

  arma::uvec res1(connection_of_from.size()), res2(connection_of_to.size());

  if(connection_of_from.size()>0) {
    std::set<unsigned int>::iterator itr;
    int i = 0;
    for (itr = connection_of_from.begin(); itr != connection_of_from.end(); itr++) {
      res1.at(i) =  object.current_stats.find_from_to(*itr, to);
      i++;
    }
  }
  if(connection_of_to.size()>0) {
    std::set<unsigned int>::iterator itr;
    int i = 0;
    for (itr = connection_of_to.begin(); itr != connection_of_to.end(); itr++) {
      res2.at(i) =  object.current_stats.find_from_to(*itr, from);
      i++;

    }
  }


  res = arma::join_cols(res1,res2);
  arma::uvec cols(res.size(), arma::fill::value(col_number));
  arma::umat locs = arma::join_horiz(res,cols);
  // Differentiate between start and end of an interaction
  if(type) {
    if(transformation == "identity"){
      object.current_stats.add_stats(locs, 1.0);
    } else if (transformation == "log"){
      object.current_stats.log_add_stats(locs, 1.0);
    } else if (transformation == "recip"){
      object.current_stats.recip_add_stats(locs, 1.0);
    } else if (transformation == "bin"){
      object.current_stats.set_stats(locs, 1.0);
    }
  } else {
    if(transformation == "identity"){
      object.current_stats.add_stats(locs, -1.0);
    } else if (transformation == "log"){
      object.current_stats.log_add_stats(locs, -1.0);
    } else if (transformation == "recip"){
      object.current_stats.recip_add_stats(locs, - 1.0);
    } else if (transformation == "bin"){
      object.current_stats.set_stats(locs, 0.0);
    }
  }
  return(res);
}



arma::uvec stat_current_triangle(Data_DEM &object,
                                     arma::mat & data,
                                     unsigned int &from,
                                     unsigned int &to,
                                     unsigned int &number_event,
                                     unsigned int col_number,
                                     std::string transformation,                                     bool type){

  // The triangular statistics of what statistics are affected by from -> to?
  // -> Of i-h and j-h, where h is a common partner of from and to + 1
  // -> else no change
  // (if there is not yet an event between from and to, which will not occurr for interaction data)
  arma::uvec partner = object.current_interactions.get_common_partners(from, to,"OSP");
  // Rcpp::Rcout << partner.size() << std::endl;
  arma::uvec res;
  double partner_size = partner.size();
  if(partner_size>0) {
    // For the pair from->to the current common partners are augmented by the number of common partners
    // arma::umat locs_tmp = {object.current_stats.find_from_to(from, to),col_number};
    if(type) {
      if(transformation == "identity"){
        // Rcpp::Rcout << "Before +1" << std::endl;
        // Rcpp::Rcout << object.current_stats.data.at(object.current_stats.find_from_to(from, to),col_number) << std::endl;
        object.current_stats.add_stat(object.current_stats.find_from_to(from, to),col_number,partner_size);
        // Rcpp::Rcout << "After +1" << std::endl;
        // Rcpp::Rcout << object.current_stats.data.at(object.current_stats.find_from_to(from, to),col_number) << std::endl;
      } else if (transformation == "log"){
        object.current_stats.log_add_stat(object.current_stats.find_from_to(from, to),col_number, partner_size);
      } else if (transformation == "recip"){
        object.current_stats.recip_add_stat(object.current_stats.find_from_to(from, to),col_number, partner_size);
      } else if (transformation == "bin"){
        object.current_stats.set_stat(object.current_stats.find_from_to(from, to),col_number, 1.0);
      }
    } else {
      if(transformation == "identity"){
        // Rcpp::Rcout << "Before" << std::endl;
        // Rcpp::Rcout << object.current_stats.data.at(object.current_stats.find_from_to(from, to),col_number) << std::endl;
        // Rcpp::Rcout << -partner_size << std::endl;
        object.current_stats.add_stat(object.current_stats.find_from_to(from, to),col_number, -partner_size);
        // Rcpp::Rcout << "After" << std::endl;
        // Rcpp::Rcout << object.current_stats.data.at(object.current_stats.find_from_to(from, to),col_number) << std::endl;
      } else if (transformation == "log"){
        object.current_stats.log_add_stat(object.current_stats.find_from_to(from, to),col_number, -partner_size);
      } else if (transformation == "recip"){
        object.current_stats.recip_add_stat(object.current_stats.find_from_to(from, to),col_number, - partner_size);
      } else if (transformation == "bin"){
        object.current_stats.set_stat(object.current_stats.find_from_to(from, to),col_number, 0.0);
      }
    }

    // if(type){
    //   object.current_stats.data.at( object.current_stats.find_from_to(from, to), col_number) += partner.size();
    // } else {
    //   object.current_stats.data.at( object.current_stats.find_from_to(from, to), col_number) -= partner.size();
    // }


    arma::uvec changes(partner.size()*2);
    changes.at(0) = object.current_stats.find_from_to(from, to);
    int a = 0;
    for(int i = 0; i<partner.size(); i++) {
      changes.at(a) = object.current_stats.find_from_to(from, partner.at(i));
      a ++;
    }
    for(int i = 0; i<partner.size(); i++) {
      changes.at(a) = object.current_stats.find_from_to(to, partner.at(i));
      a ++;
    }
    arma::uvec cols(changes.size(), arma::fill::value(col_number));
    arma::umat locs = arma::join_horiz(changes,cols);
    // Differentiate between start and end of an interaction
    if(type) {
      if(transformation == "identity"){
        object.current_stats.add_stats(locs, 1.0);
      } else if (transformation == "log"){
        object.current_stats.log_add_stats(locs, 1.0);
      } else if (transformation == "recip"){
        object.current_stats.recip_add_stats(locs, 1.0);
      } else if (transformation == "bin"){
        object.current_stats.set_stats(locs, 1.0);
      }
    } else {
      if(transformation == "identity"){
        object.current_stats.add_stats(locs, -1.0);
      } else if (transformation == "log"){
        object.current_stats.log_add_stats(locs, -1.0);
      } else if (transformation == "recip"){
        object.current_stats.recip_add_stats(locs, - 1.0);
      } else if (transformation == "bin"){
        object.current_stats.set_stats(locs, 0.0);
      }
    }
    res = changes;
  }
  return(res);
}

arma::uvec stat_general_triangle(Data_DEM &object,
                                     arma::mat & data,
                                     unsigned int &from,
                                     unsigned int &to,
                                     unsigned int &number_event,
                                     unsigned int col_number,
                                     std::string transformation,
                                     bool type){
  // The triangular statistics of what statistics are affected by from -> to?
  // -> Of i-h and j-h, where h is a common partner of from and to + 1
  // -> else no change
  // (if there is not yet an event between from and to, which will not occur for interaction data)
  arma::uvec res;
  // For the general type of the statistic, we only change any values if the processed event is a start.
  // In the alternative case nothing is changed, since the overall startistics are unchanged
  if(type) {
    // The changes are only carried out if they did not interact before
    if(!object.general_interactions.have_interacted(from,to)){
      arma::uvec partner = object.general_interactions.get_common_partners(from, to,"OSP");
      if(partner.size()>0) {
        // For the pair from->to the current common partners are augmented by the number of common partners
        if(transformation == "identity"){
          object.current_stats.add_stat(object.current_stats.find_from_to(from, to), col_number, partner.size());
        } else if (transformation == "log"){
          object.current_stats.log_add_stat(object.current_stats.find_from_to(from, to), col_number, partner.size());
        } else if (transformation == "recip"){
          object.current_stats.recip_add_stat(object.current_stats.find_from_to(from, to), col_number, partner.size());
        } else if (transformation == "bin"){
          object.current_stats.set_stat(object.current_stats.find_from_to(from, to),col_number, 1.0);
        }
        arma::uvec changes(partner.size()*2);
        changes.at(0) = object.current_stats.find_from_to(from, to);
        int a = 0;
        for(int i = 0; i<partner.size(); i++) {
          changes.at(a) = object.current_stats.find_from_to(from, partner.at(i));
          a ++;
        }
        for(int i = 0; i<partner.size(); i++) {
          changes.at(a) = object.current_stats.find_from_to(to, partner.at(i));
          a ++;
        }
        arma::uvec cols(changes.size(), arma::fill::value(col_number));
        arma::umat locs = arma::join_horiz(changes,cols);
        // Differentiate between start and end of an interaction
        if(transformation == "identity"){
          object.current_stats.add_stats(locs, 1.0);
        } else if (transformation == "log"){
          object.current_stats.log_add_stats(locs, 1.0);
        } else if (transformation == "recip"){
          object.current_stats.recip_add_stats(locs, 1.0);
        }  else if (transformation == "bin"){
          object.current_stats.set_stats(locs, 1.0);
        }
        res = changes;
      }
    }
  }
  return(res);
}

arma::uvec stat_current_interaction(Data_DEM &object,
                                        arma::mat & data,
                                        unsigned int &from,
                                        unsigned int &to,
                                        unsigned int &number_event,
                                        unsigned int col_number,
                                        std::string transformation,                                     bool type){
  if(type){
    // Is changed 1/ t_l - t_{l-1} for all events that are currently interacting
    // Rcout << "Here" << std::endl;
    arma::uvec currently_interacting = object.current_stats.get_currently_interacting();
    double change = 0;
    // Rcout << number_event << std::endl;
    // print_vector(object.changepoints);
    // Rcout << "Here" << std::endl;
    // If the event is the first event the change between consecutive changes is the change
    if(number_event>0){
      // Rcout << object.changepoints.at(number_event) << std::endl;
      // Rcout << object.changepoints.at(number_event-1) << std::endl;

      change = object.changepoints.at(number_event) - object.changepoints.at(number_event-1);
      // Rcout << change << std::endl;
    }
    // Update the respective fields
    arma::uvec cols(currently_interacting.size(), arma::fill::value(col_number));
    arma::umat locs = arma::join_horiz(currently_interacting,cols);
    if(transformation == "identity"){
      object.current_stats.add_stats(locs, change);
    } else if (transformation == "log"){
      object.current_stats.log_add_stats(locs, change);
    } else if (transformation == "recip"){
      object.current_stats.recip_add_stats(locs, change);
    }  else if (transformation == "bin"){
      Rcpp::stop("Binary transformation not implemented for current interaction");
    }
    // Rcout << "Here" << std::endl;
    return(currently_interacting);
  } else {
    // If the event is an end to an interaction, then the respective statistic should be put at one of the two actors where the event was ended
    arma::uvec res(1);
    res.at(0) = object.current_stats.find_from_to(from, to);
    if(transformation == "identity"){
      object.current_stats.data.at(res.at(0), col_number) = 0;
    } else if (transformation == "log"){
      object.current_stats.data.at(res.at(0), col_number) = 0;
    } else if (transformation == "recip"){
      object.current_stats.data.at(res.at(0), col_number) = 1;
    } else if (transformation == "bin"){
      Rcpp::stop("Binary transformation not implemented for current interaction");
    }
    return(res);
  }
}

arma::uvec stat_number_interaction(Data_DEM &object,
                                       arma::mat & data,
                                       unsigned int &from,
                                       unsigned int &to,
                                       unsigned int &number_event,
                                       unsigned int col_number,
                                       std::string transformation,
                                       bool type){
  if(!type){
    arma::uvec res = {object.current_stats.find_from_to(from,to)};
    arma::uvec col_n = {col_number};
    arma::umat locs = arma::join_horiz(res,col_n);
    // object.current_stats.log_add_stats(locs,1);
    if(transformation == "identity"){
      object.current_stats.add_stats(locs, 1.0);
    } else if (transformation == "log"){
      object.current_stats.log_add_stats(locs, 1.0);
    } else if (transformation == "recip"){
      object.current_stats.recip_add_stats(locs, 1.0);
    }  else if (transformation == "bin"){
      object.current_stats.set_stats(locs, 1.0);
    }
    return(res);
  } else {
    arma::uvec res;
    return(res);
  }
}

