// Copyright 2025 BPCellsProjects contributors
// Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
// https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
// <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
// option. This file may not be copied, modified, or distributed
// except according to those terms.

#include <Rcpp.h>

#include <vector>

#include "cpp/selections/selection_masks.cpp"

using namespace Rcpp;


inline std::vector<const char *>
make_cptr_array(const Rcpp::CharacterVector &cv)
{
    std::vector<const char *> out(cv.size());
    for (R_xlen_t i = 0; i < cv.size(); ++i)
        out[i] = CHAR(cv[i]);
    return out;
}


// [[Rcpp::export]]
List rcpp_hello_world() {
    CharacterVector x = CharacterVector::create("foo", "bar");
    NumericVector y = NumericVector::create(0.0, 1.0);
    List z = List::create(x, y);
    return z;
}

// Get the selections for each matrix
// @param selection Logical selection indicating for each row/feature, which
// columns to take.  TRUE if  taking, False, if not.
// @param dimension_sums Number of rows/cols within each matrix.  attr `names`
// should have names of every matrix.
//     Order should be the same as `selection`
// [[Rcpp::export]]
List get_subset_from_logical_selection_rcpp(
    const LogicalVector &selection, const NumericVector &dimension_sums) {
    // view over the flattened logical mask
    std::span sel(LOGICAL(selection), selection.size());

    std::vector<int> dims = as<std::vector<int>>(dimension_sums);
    // view over the dimension-count buffer
    std::span dims_span(dims);
    std::vector<const char *> name_ptr  = make_cptr_array(dimension_sums.names());
    std::span names_span(name_ptr);

    // make sure that the number of logicals match the number of feature
    if (std::accumulate(dims.begin(), dims.end(), 0) != sel.size()) {
        Rcerr << "Length of feature selection does not match total features";
    }
    auto matrix_map = subset_kernel_logical(sel, dims_span, names_span);
    // output list that will receive per-matrix masks
    List out;
    for (auto &kv : matrix_map) {
        out.push_back(LogicalVector(kv.second.begin(), kv.second.end()),
                      kv.first);
    }
    return out;
}

//  [[Rcpp::export]]
List get_subset_from_integer_selection_rcpp(
    const NumericVector &selection, const NumericVector &dimension_sums) {
    // Numeric vectors are held internally as doubles, create internal representation as ints
    std::span<const double> sel(selection.begin(), selection.size());
    // view over the dimension-count buffer
    std::vector<int> dims = as<std::vector<int>>(dimension_sums);
    std::span dims_span(dims);
    std::vector<const char *> name_ptr  = make_cptr_array(dimension_sums.names());
    std::span names_span(name_ptr);
    auto matrix_map = subset_kernel_integer(sel, dims_span, names_span);
    List out;
    for (auto &kv : matrix_map) {
        out.push_back(NumericVector(kv.second.begin(), kv.second.end()),
                      kv.first);
    }
    return out;

}


// [[Rcpp::export]]
List get_subset_from_character_selection_rcpp(
    const CharacterVector &selection, const List &dimension_names) {
    std::vector<const char *> selection_ptr = make_cptr_array(selection);
    std::span<const char* const> selection_span(selection_ptr);
    std::vector<std::vector<const char *>> dimension_buf; 
    std::vector<std::span<const char* const>> dimension_span;
    for (SEXP item : dimension_names) {
        auto cv = as<CharacterVector>(item);
        dimension_buf.push_back(make_cptr_array(cv));
        dimension_span.emplace_back(dimension_buf.back());
    }
    std::vector<const char *> name_ptr = make_cptr_array(dimension_names.names());
    std::span names_span(name_ptr);
    auto matrix_map = subset_kernel_character(selection_span, dimension_span, names_span);
    List out;
    for (auto &kv : matrix_map) {
        out.push_back(CharacterVector(kv.second.begin(), kv.second.end()), kv.first);
    }
    return out;
}