#include <RcppEigen.h>
#include <Rcpp.h>
// [[Rcpp::depends(RcppEigen)]]
using namespace Rcpp;

// Labels are used as indices, so each one must be from 1 to 'n'. NA is the
// lowest integer, so it is below 1.
static void checkLabels(const IntegerVector &labels, const int n,
    const char *name, const char *number)
{
  if (n < 1) {
    stop("'%s' must be at least 1.", number);
  }
  for (R_xlen_t i = 0; i < labels.size(); ++i) {
    if (labels[i] < 1 || labels[i] > n) {
      stop("The entries in '%s' need to be between 1 and '%s'.", name, number);
    }
  }
}

// Function to sum the counts for all cells that belong to a population together
//Performs the same function as .colSumByGroup but for sparse matrices
// [[Rcpp::export]]
Rcpp::NumericMatrix colSumByGroupSparse(
    const Eigen::Map<Eigen::SparseMatrix<double> > &counts,
    const IntegerVector &group,
    const int &K)
{
  // Perform error checking
  if (counts.cols() != group.size())
  {
    stop("Length of 'group' must be equal to the number of columns in 'counts'.");
  }
  checkLabels(group, K, "group", "K");
  
  NumericMatrix x(counts.rows(), K); 

  for (int j = 0; j < counts.cols(); ++j)
  {
    for (Eigen::Map<Eigen::SparseMatrix<double> >::InnerIterator i_(counts, j); i_; ++i_)
    {
      x(i_.index(), group[j] - 1) += i_.value();
    }
  }

  return x;
}


// Function to sum the counts for all features that belong to a module together
//Performs the same function as .rowSumByGroup but for sparse matrices
// [[Rcpp::export]]
Rcpp::NumericMatrix rowSumByGroupSparse(
    const Eigen::Map<Eigen::SparseMatrix<double> > &counts,
    const IntegerVector &group,
    const int &L)
{
  // Perform error checking
  if (counts.rows() != group.size())
  {
    stop("Length of 'group' must be equal to the number of rows in 'counts'.");
  }
  checkLabels(group, L, "group", "L");
  
  NumericMatrix x(L, counts.cols()); 
  
  for (int j = 0; j < counts.cols(); ++j)
  {
    for (Eigen::Map<Eigen::SparseMatrix<double> >::InnerIterator i_(counts, j); i_; ++i_)
    {
      x(group[i_.index()] - 1, j) += i_.value();
    }
  }
  
  return x;
}







// Function to change the counts for a cells previously assigned to one group
// that have now been assigned to another group. Performs the same function
// as .colSumByGroupChange but for sparse matrices
// [[Rcpp::export]]
Rcpp::NumericMatrix colSumByGroupChangeSparse(
    const Eigen::Map<Eigen::SparseMatrix<double> > &counts,
    const NumericMatrix &px,
    const IntegerVector &group,
    const IntegerVector &pgroup,
    const int &K)
{
  // Perform error checking
  if (counts.cols() != group.size())
  {
    stop("Length of 'group' must be equal to the number of columns in 'counts'.");
  }
  if(group.size() != pgroup.size())
  {
    stop("Length of 'group' must equal 'pgroup'.");  
  }
  checkLabels(group, K, "group", "K");
  checkLabels(pgroup, K, "pgroup", "K");
  if(px.rows() != counts.rows()) 
  {
    stop("'px' and 'counts' must have the same number of rows.");
  }
  if(px.cols() != K) {
    stop("'px' must have 'K' columns.");
  }
  
  // Work on a copy so the caller's matrix isn't changed
  NumericMatrix x = Rcpp::clone(px);
  
  for (int j = 0; j < counts.cols(); ++j)
  {
    if(group[j] != pgroup[j]) {
      for (Eigen::Map<Eigen::SparseMatrix<double> >::InnerIterator i_(counts, j); i_; ++i_)
      {
        x(i_.index(), group[j] - 1) += i_.value();
        x(i_.index(), pgroup[j] - 1) -= i_.value();
      }
    }
  }
  
  return x;
}





// Function to change the counts for a features previously assigned to one group
// that have now been assigned to another group. Performs the same function
// as .rowSumByGroupChange but for sparse matrices
// [[Rcpp::export]]
Rcpp::NumericMatrix rowSumByGroupChangeSparse(
    const Eigen::Map<Eigen::SparseMatrix<double> > &counts,
    const NumericMatrix &px,
    const IntegerVector &group,
    const IntegerVector &pgroup,
    const int &L)
{
  // Perform error checking
  if (counts.rows() != group.size())
  {
    stop("Length of 'group' must be equal to the number of rows in 'counts'.");
  }
  if(group.size() != pgroup.size())
  {
    stop("Length of 'group' must equal 'pgroup'.");
  }
  checkLabels(group, L, "group", "L");
  checkLabels(pgroup, L, "pgroup", "L");
  if(px.cols() != counts.cols()) 
  {
    stop("'px' and 'counts' must have the same number of columns.");
  }
  if(px.rows() != L) {
    stop("'px' must have 'L' rows.");
  }
  
  // Work on a copy so the caller's matrix isn't changed
  NumericMatrix x = Rcpp::clone(px);
  
  for (int j = 0; j < counts.cols(); ++j)
  {
    for (Eigen::Map<Eigen::SparseMatrix<double> >::InnerIterator i_(counts, j); i_; ++i_)
    {
      if(group[i_.index()] != pgroup[i_.index()]) {
        x(group[i_.index()] - 1, j) += i_.value();
        x(pgroup[i_.index()] - 1, j) -= i_.value();
      }
    }
  }
  
  return x;
}


