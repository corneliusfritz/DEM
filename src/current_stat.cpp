#include "current_stat.h"
// [[Rcpp::depends(RcppProgress)]]
#include <RcppArmadillo.h>
#include <Rcpp.h>
#include <stdexcept>

// [[Rcpp::export]]
arma::mat combinations_directed(unsigned int x) {
  arma::vec from(x*(x-1));
  arma::vec to(x*(x-1));
  int n = 0;
  for(int a = 1; a <=x; a = a + 1 ) {
    for(int b = 1; b <= x; b = b + 1 ) {
      if( b!= a) {
        from.at(n)= a;
        to.at(n) = b;
        n ++;
      }
    }
  }
  arma::mat res;
  res = arma::join_rows(from,to);
  return res;
}

// [[Rcpp::export]]
arma::mat combinations_undirected(unsigned int x) {
  arma::vec from(x*(x-1)/2);
  arma::vec to(x*(x-1)/2);
  int n = 0;
  for(int a = 1; a <x; a ++ ) {
    for(int b = a+1; b <= x; b ++ ) {
      from.at(n)= a;
      to.at(n) = b;
      n ++;
    }
  }
  arma::mat res;
  res = arma::join_rows(from,to);
  return res;
}

void check_uvec(arma::umat to_test, unsigned int max_row, unsigned int max_column) {
  if(to_test.n_elem>0) {
    unsigned int max_to_test_row = max(to_test.col(0));
    unsigned int max_to_test_column = max(to_test.col(1));
    if(to_test.n_cols != 2) {
      throw std::invalid_argument("There need to be 2 column in the parameter not " + std::to_string(to_test.n_cols));
    }
    if(max_to_test_row>max_row) {
      throw std::invalid_argument("One of the rows is too high. Row number " + std::to_string(max_to_test_row) +
                                  " cannot be reached with the current data.");
    }
    if(max_to_test_column>max_column) {
      throw std::invalid_argument("One of the column is too high. Row number " + std::to_string(max_to_test_column) +
                                  " cannot be reached with the current data.");
    }
  }
}



Current_Stat::Current_Stat(unsigned int n_nodes_,unsigned int n_statistics,
                           bool directed_, std::vector<arma::mat> eval_at_zero) {
  n_nodes = n_nodes_;
  arma::mat combinations;
  // Instantiate the current stats at zero (since at the beginning nothing has yet occurred)
  if(directed_){
    combinations = combinations_directed(n_nodes);
  } else {
    combinations = combinations_undirected(n_nodes);
  }
  // For the statistics
  // Rcpp::Rcout <<combinations.size()/2<< std::endl;
  // Rcpp::Rcout <<n_nodes<< std::endl;
  //
  //
  // Rcpp::Rcout <<eval_at_zero.size()<< std::endl;
  arma::mat stats = arma::zeros(combinations.n_rows, n_statistics);

  // For the vector of status and the last change
  arma::mat status = arma::zeros(combinations.n_rows);
  // arma::mat avail = arma::zeros(combinations.size()/2);
  arma::mat avail = arma::ones(combinations.n_rows);
  // For the vector of the last change
  arma::mat last_change = arma::zeros(combinations.n_rows);
  // Description of the data matrix by column (as indexed):
  // 0. Pair Id -> This is just an ID to identify pairs
  // 1. Status: 0 -> the respective pair is currently not interaction, 1 -> they are interaction
  // 2. Event: 0 -> the respective pair did not just experienced an event, 1 -> they did
  // 3. Node i of the pair (combinations.row(0))
  // 4. Node j of the pair (combinations.row(1))
  // 5. Is node i available?
  // 6. Is node j available?
  // 7- Inf.  One column for each statistic provided in upstream declarations (stats)
  data = arma::join_rows(arma::join_rows(arma::regspace(1,combinations.n_rows), status, status),
                         arma::join_rows(combinations,avail,avail, stats));
  // Fill the data with the matrices given in eval_at_zero
  arma::umat positions = arma::conv_to<arma::umat>::from(combinations-1); // -1 since the index starts at 0 not 1 for the matrices
  arma::uvec eids = sub2ind( size(eval_at_zero.at(0)), positions.t() );
  // Rcpp::Rcout << eval_at_zero.size() << std::endl;

  for(int n = 0; n<eval_at_zero.size(); n++){
    // Rcpp::Rcout << n << std::endl;
    // Rcpp::Rcout << eval_at_zero.at(n).n_rows << std::endl;
    // Rcpp::Rcout << eval_at_zero.at(n).n_cols << std::endl;
    data.col(7+n) = eval_at_zero.at(n).elem(eids);
  }

  directed = directed_;
  // Rcpp::Rcout << "Worked" << std::endl;
}

arma::mat Current_Stat::return_data(){
  return(data);
}
void Current_Stat::clear() {
  // Rcpp::Rcout << "Here"<< std::endl;
  arma::mat combinations;
  // Instantiate the current stats at zero (since at the beginning nothing has yet occurred)
  if(directed){
    combinations = combinations_directed(n_nodes);
  } else {
    combinations = combinations_undirected(n_nodes);
  }
  // For the statistics
  // Rcpp::Rcout <<combinations.size()/2<< std::endl;
  // Rcpp::Rcout << data.n_cols-5<< std::endl;

  arma::mat stats = arma::zeros(combinations.size()/2, data.n_cols-5);
  // Rcpp::Rcout <<"3."<< std::endl;
  arma::mat status = arma::zeros(combinations.size()/2);
  // arma::mat avail = arma::zeros(combinations.size()/2);
  arma::mat avail = arma::ones(combinations.size()/2);
  data = arma::join_rows(arma::join_rows(arma::regspace(1,combinations.size()/2), status, status), arma::join_rows(combinations,avail,avail, stats));
}

arma::uvec Current_Stat::find_from_tos(arma::uvec froms, arma::uvec tos) {
  int size = froms.size();
  if(size != tos.size()) {
    throw std::invalid_argument( "froms and tos should be of the same length" );
  }
  arma::uvec res(size);
  for(int i = 0; i<froms.size(); i++) {
    res.at(i) = find_from_to(froms.at(i), tos.at(i));
  }
  return(res);
}

arma::uvec Current_Stat::find_from(unsigned int from){
  if(from > n_nodes){
    throw std::invalid_argument("The values that you want to find have to be below " + std::to_string(n_nodes) );
  }

  if(directed){
    return(arma::conv_to<arma::uvec>::from(arma::regspace(0,n_nodes-2) + (n_nodes-1)*(from-1)));
  } else {
    // c(0,cumsum(n_nodes-1:( from-1)))[from] + ((from+1):n_nodes-from)
    // arma::vec tmp = arma::cumsum(n_nodes - arma::regspace(1,from-1));
    // tmp = join_horiz(0, tmp);
    // Rcpp::Rcout << arma::cumsum(n_nodes - arma::regspace(1,from-1)) << std::endl;
    // n_nodes*(from-1) - (from)*(from-1)/2 + 1:(n_nodes-from)
    if(from == n_nodes){
      arma::uvec res;
      return(res);
    } else {
      return(arma::conv_to<arma::uvec>::from(n_nodes*(from-1) - (from)*(from-1)/2 + arma::regspace(1,n_nodes - from) -1));
    }
  }
}

arma::uvec Current_Stat::find_froms(arma::uvec froms){
  arma::umat out  = find_from(froms.at(0));
  // std::vector<arma::vec> res(froms.size());
  for(int i = 1; i<froms.size(); i++){
    out = join_horiz(out, find_from(froms.at(i)));
    // res.at(i) = find_from(froms.at(i));
  }
  return(out.as_col());
}

arma::uvec Current_Stat::find_tos(arma::uvec tos){
  arma::umat out  = find_to(tos.at(0));
  for(int i = 1; i<tos.size(); i++){
    out = join_horiz(out, find_to(tos.at(i)));
  }
  return(out.as_col());
}

arma::uvec Current_Stat::find_to(unsigned int to){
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
    }

  }
  return(arma::conv_to<arma::uvec>::from(res));
}
void Current_Stat::set_event(unsigned int from, unsigned int to){
  // The second position of the data matrix relates to the status
  data.at(find_from_to(from,to), 2) = 1;
}

void Current_Stat::reset_event(unsigned int from, unsigned int to){
  // The second position of the data matrix relates to the status
  data.at(find_from_to(from,to), 2) = 0;
}

// This function is needed for cases where simultaneous interactions are not possible
void Current_Stat::not_avail(unsigned int to_change){
  arma::uvec tmp = find_from(to_change);
  arma::uvec cols(tmp.size(), arma::fill::value(5));
  arma::umat locs = arma::join_horiz(tmp,cols);
  // Rcpp::Rcout << to_change<< std::endl;
  // Rcpp::Rcout << tmp<< std::endl;
  // Rcpp::Rcout << cols<< std::endl;
  // Rcpp::Rcout << size(data) << std::endl;
  // Rcpp::Rcout << data.n_rows << std::endl;
  // Rcpp::Rcout << data.n_cols << std::endl;
  arma::uvec eids = sub2ind( size(data), locs.t() );
  data.elem( eids ) = arma::vec(tmp.size(), arma::fill::value(0));
  // Rcpp::Rcout << "Here"<< std::endl;
  tmp = find_to(to_change);
  // Rcpp::Rcout << "Here"<< std::endl;
  arma::uvec cols_2(tmp.size(), arma::fill::value(6));
  locs = arma::join_horiz(tmp,cols_2);
  eids = sub2ind( size(data), locs.t() );
  // Rcpp::Rcout << "Here"<< std::endl;
  data.elem( eids ) = arma::vec(tmp.size(), arma::fill::value(0));
}

void Current_Stat::now_avail(unsigned int to_change){
  arma::uvec tmp = find_from(to_change);
  arma::uvec cols(tmp.size(), arma::fill::value(5));
  arma::umat locs = arma::join_horiz(tmp,cols);
  // Rcpp::Rcout << to_change<< std::endl;
  // Rcpp::Rcout << tmp<< std::endl;
  // Rcpp::Rcout << cols<< std::endl;
  arma::uvec eids = sub2ind( size(data), locs.t() );
  data.elem( eids ) = arma::vec(tmp.size(), arma::fill::value(1));
  // Rcpp::Rcout << "Here"<< std::endl;
  tmp = find_to(to_change);
  // Rcpp::Rcout << "Here"<< std::endl;
  arma::uvec cols_2(tmp.size(), arma::fill::value(6));
  locs = arma::join_horiz(tmp,cols_2);
  eids = sub2ind( size(data), locs.t() );
  // Rcpp::Rcout << "Here"<< std::endl;
  data.elem( eids ) = arma::vec(tmp.size(), arma::fill::value(1));
}

void Current_Stat::set_status(unsigned int from, unsigned int to, unsigned int status){
  // The second position of the data matrix relates to the status
  data.at(find_from_to(from,to), 1) = status;
}
unsigned int Current_Stat::get_status(unsigned int from, unsigned int to){
  return(data.at(find_from_to(from,to), 1));
}
arma::uvec Current_Stat::get_currently_interacting() {
  arma::uvec res = arma::find(data.col(1) == 1);
  return(res);
}

arma::uvec Current_Stat::get_currently_noninteracting() {
  arma::uvec res = arma::find(data.col(1) ==0);
  return(res);
}
unsigned int Current_Stat::find_from_to(unsigned int from,unsigned int to){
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

// arma::uvec Current_Stat::find_from_tos(arma::vec froms, arma::vec tos){
//   arma::uvec out(froms.size());
//   for(int i = 1; i<tos.size(); i++){
//     out.at(i) = find_from_to(froms.at(i),tos.at(i));
//   }
//   return(out);
// }

// void Current_Stat::update_last_change(arma::uvec locs_vec,double time){
//   arma::uvec cols(locs_vec.size(), arma::fill::value(0));
//   arma::umat locs = arma::join_horiz(locs_vec,cols);
//   // Rcpp::Rcout << data.submat(locs_vec,cols)<< std::endl;
//   set_stats(locs, time);
//   // Rcpp::Rcout << data.submat(locs_vec,cols)<< std::endl;
//
// }
void Current_Stat::set_stats(arma::umat locs,double new_value){
  if(locs.n_elem>0) {
    check_uvec(locs,  max(locs.col(0)),  max(locs.col(1)));
    arma::uvec eids = sub2ind( size(data), locs.t() );
    data.elem( eids ) = arma::vec(eids.size(), arma::fill::value(new_value));
  }
}

// This functions changes the suff statics from x to x+val
void Current_Stat::change_stats(arma::umat locs,double new_value){
  if(locs.n_elem>0) {
    check_uvec(locs,  max(locs.col(0)),  max(locs.col(1)));
    arma::uvec eids = sub2ind( size(data), locs.t() );
    data.elem( eids ) += new_value;
  }
}
// This functions changes the suff statics from 1/x to 1/(x+val)
void Current_Stat::recip_add_stats(arma::umat locs, double val = 1){
  if(locs.n_elem>0) {
    check_uvec(locs,  max(locs.col(0)),  max(locs.col(1)));
    arma::uvec eids = sub2ind( size(data), locs.t() );
    // Rcpp::Rcout << "Old values:" << std::endl;
    // Rcpp::Rcout <<  data.elem( eids ) << std::endl;
    // Rcpp::Rcout << "New values:" << std::endl;
    // Rcpp::Rcout <<  pow(pow(data.elem( eids ),-1)+val,-1)<< std::endl;
    // Rcpp::Rcout << "Change value:" + std::to_string(val) << std::endl;
    data.elem( eids ) = pow(pow(data.elem( eids ),-1)+val,-1);
  }
}

void Current_Stat::recip_add_stat(int where, int column, double val = 1){
  data.at(where, column) = pow(pow(data.at(where, column),-1)+val,-1);
}

// This functions changes the suff statics from log(x) to log(x+val)
void Current_Stat::log_add_stats(arma::umat locs, double val = 1){
  if(locs.n_elem>0) {
    check_uvec(locs,  max(locs.col(0)),  max(locs.col(1)));
    arma::uvec eids = sub2ind( size(data), locs.t() );
    // Rcpp::Rcout << "Old values:" << std::endl;
    // Rcpp::Rcout <<  data.elem( eids ) << std::endl;
    // Rcpp::Rcout << "New values:" << std::endl;
    // Rcpp::Rcout <<  pow(pow(data.elem( eids ),-1)+val,-1)<< std::endl;
    // Rcpp::Rcout << "Change value:" + std::to_string(val) << std::endl;
    // data.elem( eids ) = round(data.elem(eids) * 100000) / 100000;
    data.elem( eids ) = log(exp(data.elem(eids))+val);
    // data.elem( eids ) = round(data.elem(eids) * 100000) / 100000;

    // if(min(data.elem(eids))< (0)){
    //   Rcpp::Rcout << "Old values:" << std::endl;
    //   Rcpp::Rcout <<  log(exp(data.elem(eids))-val);
    //   Rcpp::Rcout << "New values:" << std::endl;
    //   Rcpp::Rcout <<  round(data.elem(eids) * 100000) / 100000;
    //   Rcpp::Rcout << "Change value:" + std::to_string(val) << std::endl;
    // }

  }
}

void Current_Stat::set_stat(int where, int column, double val = 1){
  data.at(where, column) =val;
}

void Current_Stat::log_add_stat(int where, int column, double val = 1){
  data.at(where, column) =log(exp(data.at(where, column))+val);
}

void Current_Stat::add_stat(int where, int column, double val = 1){
  // Rcpp::Rcout <<  data.at(where, column)<< std::endl;
  // Rcpp::Rcout <<  val<< std::endl;
  data.at(where, column) += val;
  // Rcpp::Rcout <<  data.at(where, column)<< std::endl;
}

void Current_Stat::add_stats(arma::umat locs, double val = 1){
  if(locs.n_elem>0) {
    check_uvec(locs,  max(locs.col(0)),  max(locs.col(1)));
    arma::uvec eids = sub2ind( size(data), locs.t() );
    data.elem( eids ) += val;
  }
}

// void Current_Stat::subtract_stats(arma::umat locs, double val = 1){
//   if(locs.n_elem>0) {
//     check_uvec(locs,  max(locs.col(0)),  max(locs.col(1)));
//     arma::uvec eids = sub2ind( size(data), locs.t() );
//     data.elem( eids ) -= val;
//   }
// }


// //
// // [[Rcpp::export]]
// arma::mat tryings(arma::mat edgelist_, unsigned int n_nodes_,int from, int to, bool directed){
//   Current_Stat tmp(n_nodes_,2, directed);
//   arma::vec tos(2);
//   tos.at(0) = from;
//   tos.at(1) = to;
//   int alt = tmp.find_from_to(from, to);
//   int alt2 = tmp.find_from_to( to, from);
//   arma::uvec alt3 = tmp.find_froms(tos);
//   arma::uvec alt4 = tmp.find_tos(tos).as_col();
//   // arma::uvec alt_2 = arma::conv_to<arma::uvec>::from(tmp.find_froms(tos).as_col());
//   tmp.set_status(from, to, 1.0);
//   tmp.set_status(to, from, 1.0);
//   // Rcpp::Rcout << tmp.data << std::endl;
//   // Rcpp::Rcout << tmp.get_currently_interacting()<< std::endl;
//   Rcpp::Rcout << tmp.data.row(alt) << std::endl;
//   Rcpp::Rcout << tmp.data.row(alt2) << std::endl;
//   Rcpp::Rcout << tmp.data.rows(alt3) << std::endl;
//   Rcpp::Rcout << tmp.data.rows(alt4) << std::endl;
//   return(tmp.data);
//   // tmp.nodes;
// }
