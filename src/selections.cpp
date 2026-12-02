#include <Rcpp.h>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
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

static std::uint64_t selection_size(const IntegerVector &dimension_sums) {
    if (dimension_sums.size() > 0 && !dimension_sums.hasAttribute("names")) {
        stop("Selection dimensions must be named.");
    }
    std::uint64_t total = 0;
    for (int dim : dimension_sums) {
        if (dim < 0) stop("Selection dimensions must be non-negative and cannot contain NA.");
        total += dim;
    }
    return total;
}


// [[Rcpp::export]]
List rcpp_hello_world() {
    CharacterVector x = CharacterVector::create("foo", "bar");
    NumericVector y = NumericVector::create(0.0, 1.0);
    List z = List::create(x, y);
    return z;
}

// Seconds on a monotonic clock, so log durations never go negative when the wall clock is stepped.
// [[Rcpp::export]]
double steady_clock_seconds_rcpp() {
    auto now = std::chrono::steady_clock::now().time_since_epoch();
    return std::chrono::duration<double>(now).count();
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
    if (selection_size(dimension_sums) != static_cast<std::uint64_t>(selection.size())) {
        stop("Logical selection must contain exactly one value per cell or feature.");
    }
    if (selection.size() == 0) return List::create();
    std::span sel(LOGICAL(selection), selection.size());
    if (std::find(sel.begin(), sel.end(), NA_LOGICAL) != sel.end()) {
        stop("Logical selection cannot contain NA.");
    }
    // view over the dimension-count buffer
    std::span<const int> dims(dimension_sums.begin(), dimension_sums.size());
    std::vector<const char *> name_ptr  = make_cptr_array(dimension_sums.names());
    std::span names(name_ptr);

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

// [[Rcpp::export]]
List get_subset_from_integer_selection_rcpp(
    const NumericVector &selection, const IntegerVector &dimension_sums) {
    if (selection.size() == 0) return List::create();
    const auto total = selection_size(dimension_sums);
    if (total > std::numeric_limits<int>::max()) {
        stop("Too many cells or features for numeric selection. Select by name instead.");
    }
    for (double index : selection) {
        if (!std::isfinite(index) || index < 1 || index > total || index != std::trunc(index)) {
            stop("Numeric selection must contain whole-number indices between 1 and the total number of cells or features.");
        }
    }
    std::span<const double> sel(selection.begin(), selection.size());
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
