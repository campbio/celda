#include <R.h>
#include <Rinternals.h>
#include <R_ext/RS.h>

// Labels are used as indices, so each one must be from 1 to the number of
// levels. A factor made by hand can have others.
static void checkLabels(const int *labels, int n, int nl)
{
  for (int i = 0; i < n; i++) {
    if (labels[i] == NA_INTEGER) {
      error("Labels in group and pgroup must not be NA.");
    }
    if (labels[i] < 1 || labels[i] > nl) {
      error("Labels in group and pgroup must be from 1 to the number of levels.");
    }
  }
}

SEXP _rowSumByGroup(SEXP R_x, SEXP R_group)
{
  // R_xlen_t, as a position in a large matrix doesn't fit in an int
  R_xlen_t i, j;
  R_xlen_t nr = nrows(R_x);
  R_xlen_t nc = ncols(R_x);
  int *x = INTEGER(R_x);

  // If the grouping variable is not a factor, throw an error
  if (!isFactor(R_group)) {
    error("The grouping argument must be a factor");
  }

  int *group = INTEGER(R_group);
  R_xlen_t nl = nlevels(R_group);
  // If the sizes of the grouping variable and matrix do not match, throw an error
  if (LENGTH(R_group) != nr) {
    error("The length of the grouping argument must match the number of rows in the matrix");
  }
  checkLabels(group, nr, nl);
  
  // Allocate a variable for the return matrix
  SEXP R_ans;
  PROTECT(R_ans = allocMatrix(INTSXP, nl, nc));
  // Set a pointer to the return matrix and initialize the memory
  int *ans = INTEGER(R_ans);
  Memzero(ans, nl * nc);

  // Sum the totals for each element of the 'group' variable
  // Note: columns are iterated over before rows because the compiler appears to store expressions like
  //       'j * nr' in a temporary variable (as they do not change within inner loop);
  //       swapping the order of the outer and inner loops slows down the code ~10X
  for (j = 0; j < nc; j++) {
    for (i = 0; i < nr; i++) {
      ans[j * nl + group[i] - 1] += x[j * nr + i];
    }
  }

  UNPROTECT(1);
  return(R_ans);
}

SEXP _colSumByGroup(SEXP R_x, SEXP R_group)
{
  // R_xlen_t, as a position in a large matrix doesn't fit in an int
  R_xlen_t i, j;
  R_xlen_t nr = nrows(R_x);
  R_xlen_t nc = ncols(R_x);
  int *x = INTEGER(R_x);

  // If the grouping variable is not a factor, throw an error
  if (!isFactor(R_group)) {
    error("The grouping argument must be a factor");
  }

  int *group = INTEGER(R_group);
  R_xlen_t nl = nlevels(R_group);
  // If the sizes of the grouping variable and matrix do not match, throw an error
  if (LENGTH(R_group) != nc) {
    error("The length of the grouping argument must match the number of columns in the matrix");
  }
  checkLabels(group, nc, nl);
  
  // Allocate a variable for the return matrix
  SEXP R_ans;
  PROTECT(R_ans = allocMatrix(INTSXP, nr, nl));
  // Set a pointer to the return matrix and initialize the memory
  int *ans = INTEGER(R_ans);
  Memzero(ans, nr * nl);

  // Sum the totals for each element of the 'group' variable
  // Note: columns are iterated over before rows because the compiler appears to store expressions like
  //       'j * nr' in a temporary variable (as they do not change within inner loop);
  //       swapping the order of the outer and inner loops slows down the code ~10X
  for (j = 0; j < nc; j++) {
    for (i = 0; i < nr; i++) {
      ans[(group[j] - 1) * nr + i] += x[j * nr + i];
    }
  }

  UNPROTECT(1);
  return(R_ans);
}



SEXP _rowSumByGroupChange(SEXP R_x, SEXP R_px, SEXP R_group, SEXP R_pgroup)
{
  // R_xlen_t, as a position in a large matrix doesn't fit in an int
  R_xlen_t i, j;
  R_xlen_t nr = nrows(R_x);
  R_xlen_t nc = ncols(R_x);
  int *x = INTEGER(R_x);
  int *group = INTEGER(R_group);
  int *pgroup = INTEGER(R_pgroup);
  
  // If the grouping variable is not a factor, throw an error
  if (!isFactor(R_group) || !isFactor(R_pgroup)) {
    error("The grouping arguments must be factors");
  }
  R_xlen_t nl = nlevels(R_group);
  int nlp = nlevels(R_pgroup);
  if(nl != nlp || nl != nrows(R_px)) {
    error("group and pgroup must have the same number of levels equal to row number of px");
  }
  
  if(nc != ncols(R_px)) {
    error("x and the previously summed matrix, px, must have the same number of columns.");
  }
  if(length(R_group) != length(R_pgroup) || length(R_group) != nr) {
    error("group label and previous group label must be the same length as the number of rows in x.");
  }
  checkLabels(group, nr, nl);
  checkLabels(pgroup, nr, nl);

  // Work on a copy so the caller's matrix isn't changed
  SEXP R_ans = PROTECT(duplicate(R_px));
  int *ans = INTEGER(R_ans);

  R_xlen_t g_ix;
  R_xlen_t pg_ix;
  for (i = 0; i < nr; i++) {
    if(pgroup[i] != group[i]) {
      for (j = 0; j < nc; j++) {
        pg_ix = (j * nl) + (pgroup[i] - 1);
        g_ix = (j * nl) + (group[i] - 1);
        ans[pg_ix] -= x[j * nr + i];
        ans[g_ix] += x[j * nr + i];      
      }
    }
  }

  UNPROTECT(1);
  return(R_ans);
}



SEXP _colSumByGroupChange(SEXP R_x, SEXP R_px, SEXP R_group, SEXP R_pgroup)
{
  // R_xlen_t, as a position in a large matrix doesn't fit in an int
  R_xlen_t i, j;
  R_xlen_t nr = nrows(R_x);
  R_xlen_t nc = ncols(R_x);
  int *x = INTEGER(R_x);
  int *group = INTEGER(R_group);
  int *pgroup = INTEGER(R_pgroup);
  
  // If the grouping variable is not a factor, throw an error
  if (!isFactor(R_group) || !isFactor(R_pgroup)) {
    error("The grouping arguments must be factors");
  }
  R_xlen_t nl = nlevels(R_group);
  int nlp = nlevels(R_pgroup);
  if(nl != nlp || nl != ncols(R_px)) {
    error("group and pgroup must have the same number of levels equal to column number of px");
  }

  if(nr != nrows(R_px)) {
    error("x and the previously summed matrix, pxc must have the same number of rows");
  }
  if(length(R_group) != length(R_pgroup) || length(R_group) != nc) {
    error("group label and previous group label must be the same length as the number of columns in x.");
  }
  checkLabels(group, nc, nl);
  checkLabels(pgroup, nc, nl);

  // Work on a copy so the caller's matrix isn't changed
  SEXP R_ans = PROTECT(duplicate(R_px));
  int *ans = INTEGER(R_ans);
  
  // Sum the totals for each element of the 'group' variable,
  // But only where the group label is different than the previous label
  // Note: columns are iterated over before rows because the compiler appears to store expressions like
  //       'j * nr' in a temporary variable (as they do not change within inner loop);
  //       swapping the order of the outer and inner loops slows down the code ~10X
  for (j = 0; j < nc; j++) {
    if(group[j] != pgroup[j]) {
      for (i = 0; i < nr; i++) {
        ans[(group[j]-1) * nr + i] += x[j * nr + i];
        ans[(pgroup[j]-1) * nr + i] -= x[j * nr + i];
      }
    }
  }

  UNPROTECT(1);
  return(R_ans);
}



SEXP _rowSumByGroup_numeric(SEXP R_x, SEXP R_group)
{
  // R_xlen_t, as a position in a large matrix doesn't fit in an int
  R_xlen_t i, j;
  R_xlen_t nr = nrows(R_x);
  R_xlen_t nc = ncols(R_x);
  double *x = REAL(R_x);

  // If the grouping variable is not a factor, throw an error
  if (!isFactor(R_group)) {
    error("The grouping argument must be a factor");
  }

  int *group = INTEGER(R_group);
  R_xlen_t nl = nlevels(R_group);
  // If the sizes of the grouping variable and matrix do not match, throw an error
  if (LENGTH(R_group) != nr) {
    error("The length of the grouping argument must match the number of rows in the matrix");
  }
  checkLabels(group, nr, nl);

  // Allocate a variable for the return matrix
  SEXP R_ans;
  PROTECT(R_ans = allocMatrix(REALSXP, nl, nc));
  // Set a pointer to the return matrix and initialize the memory
  double *ans = REAL(R_ans);
  Memzero(ans, nl * nc);

  // Sum the totals for each element of the 'group' variable
  // Note: columns are iterated over before rows because the compiler appears to store expressions like
  //       'j * nr' in a temporary variable (as they do not change within inner loop);
  //       swapping the order of the outer and inner loops slows down the code ~10X
  for (j = 0; j < nc; j++) {
    for (i = 0; i < nr; i++) {
      ans[j * nl + group[i] - 1] += x[j * nr + i];
    }
  }

  UNPROTECT(1);
  return(R_ans);
}



SEXP _colSumByGroup_numeric(SEXP R_x, SEXP R_group)
{
  // R_xlen_t, as a position in a large matrix doesn't fit in an int
  R_xlen_t i, j;
  R_xlen_t nr = nrows(R_x);
  R_xlen_t nc = ncols(R_x);
  double *x = REAL(R_x);

  // If the grouping variable is not a factor, throw an error
  if (!isFactor(R_group)) {
    error("The grouping argument must be a factor");
  }

  int *group = INTEGER(R_group);
  R_xlen_t nl = nlevels(R_group);
  // If the sizes of the grouping variable and matrix do not match, throw an error
  if (LENGTH(R_group) != nc) {
    error("The length of the grouping argument must match the number of columns in the matrix");
  }
  checkLabels(group, nc, nl);

  // Allocate a variable for the return matrix
  SEXP R_ans;
  PROTECT(R_ans = allocMatrix(REALSXP, nr, nl));
  // Set a pointer to the return matrix and initialize the memory
  double *ans = REAL(R_ans);
  Memzero(ans, nr * nl);

  // Sum the totals for each element of the 'group' variable
  // Note: columns are iterated over before rows because the compiler appears to store expressions like
  //       'j * nr' in a temporary variable (as they do not change within inner loop);
  //       swapping the order of the outer and inner loops slows down the code ~10X
  for (j = 0; j < nc; j++) {
    for (i = 0; i < nr; i++) {
      ans[(group[j] - 1) * nr + i] += x[j * nr + i];
    }
  }

  UNPROTECT(1);
  return(R_ans);
}



SEXP _rowSumByGroupChange_numeric(SEXP R_x, SEXP R_px, SEXP R_group, SEXP R_pgroup)
{
  // R_xlen_t, as a position in a large matrix doesn't fit in an int
  R_xlen_t i, j;
  R_xlen_t nr = nrows(R_x);
  R_xlen_t nc = ncols(R_x);
  double *x = REAL(R_x);
  int *group = INTEGER(R_group);
  int *pgroup = INTEGER(R_pgroup);
  
  // If the grouping variable is not a factor, throw an error
  if (!isFactor(R_group) || !isFactor(R_pgroup)) {
    error("The grouping arguments must be factors");
  }
  R_xlen_t nl = nlevels(R_group);
  int nlp = nlevels(R_pgroup);
  if(nl != nlp || nl != nrows(R_px)) {
    error("group and pgroup must have the same number of levels equal to row number of px");
  }
  
  if(nc != ncols(R_px)) {
    error("x and the previously summed matrix, px, must have the same number of columns.");
  }
  if(length(R_group) != length(R_pgroup) || length(R_group) != nr) {
    error("group label and previous group label must be the same length as the number of rows in x.");
  }
  checkLabels(group, nr, nl);
  checkLabels(pgroup, nr, nl);

  // Work on a copy so the caller's matrix isn't changed
  SEXP R_ans = PROTECT(duplicate(R_px));
  double *ans = REAL(R_ans);
  
  R_xlen_t g_ix;
  R_xlen_t pg_ix;
  for (i = 0; i < nr; i++) {
    if(pgroup[i] != group[i]) {
      for (j = 0; j < nc; j++) {
        pg_ix = (j * nl) + (pgroup[i] - 1);
        g_ix = (j * nl) + (group[i] - 1);
        ans[pg_ix] -= x[j * nr + i];
        ans[g_ix] += x[j * nr + i];      
      }
    }
  }
  
  UNPROTECT(1);
  return(R_ans);
}



SEXP _colSumByGroupChange_numeric(SEXP R_x, SEXP R_px, SEXP R_group, SEXP R_pgroup)
{
  // R_xlen_t, as a position in a large matrix doesn't fit in an int
  R_xlen_t i, j;
  R_xlen_t nr = nrows(R_x);
  R_xlen_t nc = ncols(R_x);
  double *x = REAL(R_x);
  int *group = INTEGER(R_group);
  int *pgroup = INTEGER(R_pgroup);
  
  // If the grouping variable is not a factor, throw an error
  if (!isFactor(R_group) || !isFactor(R_pgroup)) {
    error("The grouping arguments must be factors");
  }
  R_xlen_t nl = nlevels(R_group);
  int nlp = nlevels(R_pgroup);
  if(nl != nlp || nl != ncols(R_px)) {
    error("group and pgroup must have the same number of levels equal to column number of px");
  }
  
  if(nr != nrows(R_px)) {
    error("x and the previously summed matrix, pxc must have the same number of rows");
  }
  if(length(R_group) != length(R_pgroup) || length(R_group) != nc) {
    error("group label and previous group label must be the same length as the number of columns in x.");
  }
  checkLabels(group, nc, nl);
  checkLabels(pgroup, nc, nl);

  // Work on a copy so the caller's matrix isn't changed
  SEXP R_ans = PROTECT(duplicate(R_px));
  double *ans = REAL(R_ans);
  
  // Sum the totals for each element of the 'group' variable,
  // But only where the group label is different than the previous label
  // Note: columns are iterated over before rows because the compiler appears to store expressions like
  //       'j * nr' in a temporary variable (as they do not change within inner loop);
  //       swapping the order of the outer and inner loops slows down the code ~10X
  for (j = 0; j < nc; j++) {
    if(group[j] != pgroup[j]) {
      for (i = 0; i < nr; i++) {
        ans[(group[j]-1) * nr + i] += x[j * nr + i];
        ans[(pgroup[j]-1) * nr + i] -= x[j * nr + i];
      }
    }
  }
  
  UNPROTECT(1);
  return(R_ans);
}



