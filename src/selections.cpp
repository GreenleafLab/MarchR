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
    const LogicalVector &selection, const IntegerVector &dimension_sums) {
    // view over the flattened logical mask
    std::span sel(LOGICAL(selection), selection.size());
    // view over the dimension-count buffer
    std::span<const int> dims(dimension_sums.begin(), dimension_sums.size());
    std::vector<const char *> name_ptr  = make_cptr_array(dimension_sums.names());
    std::span names(name_ptr);

    // make sure that the number of logicals match the number of feature
    if (std::accumulate(dimension_sums.begin(), dimension_sums.end(), 0u) != sel.size()) {
        Rcerr << "Length of feature selection does not match total features";
    }
    std::vector<std::string> names_order;
    auto matrix_map = subset_kernel_logical(sel, dims, names, names_order);
    // output list that will receive per-matrix masks
    List out;
    for (const auto &name : names_order) {
        // skip if no selection for this matrix
        if (matrix_map.find(name) != matrix_map.end()) {
            auto it = matrix_map.find(name);
            out.push_back(LogicalVector(it->second.begin(), it->second.end()), name);
        }
        
    }
    return out;
}

//  [[Rcpp::export]]
List get_subset_from_integer_selection_rcpp(
    const IntegerVector &selection, const IntegerVector &dimension_sums) {
    // Numeric vectors are held internally as doubles, create internal representation as ints
    std::span<const int> sel(selection.begin(), selection.size());
    // view over the dimension-count buffer
    std::span dims(dimension_sums.begin(), dimension_sums.size());
    std::vector<const char *> name_ptr  = make_cptr_array(dimension_sums.names());
    std::span names(name_ptr);
    std::vector<std::string> dataset_order;
    auto matrix_map = subset_kernel_integer(sel, dims, names, dataset_order);
    List out;
    for (const auto &name : dataset_order) {
        auto it = matrix_map.find(name);
        if (it != matrix_map.end()) {
            out.push_back(IntegerVector(it->second.begin(), it->second.end()), name);
        }
    }
    return out;

}


// [[Rcpp::export]]
List get_subset_from_character_selection_rcpp(
    const CharacterVector &selection, const List &dimension_names) {
    std::vector<const char *> selection_ptr = make_cptr_array(selection);
    std::span<const char* const> sel(selection_ptr);
    std::vector<std::vector<const char *>> dimension_buf; 
    std::vector<std::span<const char* const>> dimensions;
    for (SEXP item : dimension_names) {
        auto cv = as<CharacterVector>(item);
        dimension_buf.push_back(make_cptr_array(cv));
        dimensions.emplace_back(dimension_buf.back());
    }
    std::vector<const char *> name_ptr = make_cptr_array(dimension_names.names());
    std::span names(name_ptr);
    std::vector<std::string> names_order;
    auto matrix_map = subset_kernel_character(sel, dimensions, names, names_order);
    List out;
    for (const auto &name : names_order) {
        auto it = matrix_map.find(name);
        if (it != matrix_map.end()) {
            out.push_back(CharacterVector(it->second.begin(), it->second.end()), name);
        }
    }
    return out;
}