// Copyright 2025 BPCellsProjects contributors
// Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
// https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
// <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
// option. This file may not be copied, modified, or distributed
// except according to those terms.
#include <Rcpp.h>

#include <algorithm>
#include <set>
#include <span>
#include <string>
#include <unordered_map>
#include <map>
#include <vector>

#include "../utils/debug.cpp"
using namespace Rcpp;

// Generate a selection mask for each matrix from a flattened logical selection
// vector.
//
// @param selection A flattened integer span indicating selected rows/features
// (non-zero for selected).
// @param dims An integer span specifying the number of rows/features in each
// matrix. Order aligns with `selection`.
// @param names A span of const char pointers holding the names for each matrix.
// @param names_order A vector of strings specifying the order in which
// matrices should appear in the output map.  This is only used to ensure a
// consistent order of matrices in the output.
// @return An unordered map mapping matrix names to integer vectors representing
// selection masks (0/1 for each feature).
std::unordered_map<std::string, std::vector<int>> subset_kernel_logical(
    std::span<const int> selection, std::span<const int> dims,
    std::span<const char* const> names, std::vector<std::string>& names_order) {
    std::unordered_map<std::string, std::vector<int>> res;
    // Running start index
    std::size_t offset = 0;
    for (auto i = 0u; i < dims.size(); i++) {
        // Number of rows in current matrix
        auto len = dims[i];
        // View onto current block
        auto view = selection.subspan(offset, len);
        // Check if any row is selected
        bool any_selected =
            std::any_of(view.begin(), view.end(), [](int v) { return v != 0; });
        if (any_selected) {
            // Copy mask to vector<int>
            std::vector<int> mask(view.begin(), view.end());
            // Insert into map
            res[std::string(names[i])] = std::move(mask);
        }
        offset += len;
    }
    names_order = std::vector<std::string>(names.begin(), names.end());
    return res;
}

// Generate a selection mask for each matrix from a flattened integer selection
// vector.
//
// @param selection A flattened integer span indicating selected rows/features.
// @param dims An integer span specifying the number of rows/features in each
// matrix. Order aligns with `selection`.
// @param names A span of const char pointers holding the names for each matrix.
// @param names_order A vector of strings specifying the order in which
// matrices should appear in the output map.  This is only used to ensure a
// consistent order of matrices in the output.
// @return An unordered map mapping matrix names to integer vectors representing
// selection masks.
std::map<std::string, std::vector<int>> subset_kernel_integer(
    std::span<const int> selection, std::span<const int> dims,
    std::span<const char* const> names, std::vector<std::string>& names_order
) {
    std::map<std::string, std::vector<int>> res;

    // bins[n-1, n] holds the start and end position of indices held across the
    // names
    std::vector<int> bins(dims.size());
    int start = 0;
    for (auto i = 0u; i < dims.size(); i++) {
        bins[i] = start + dims[i];
        start = bins[i];
    }

    // Create a bin offset map
    // Used to correct the indices from global concat matrix, to individual
    // matrix indices
    std::unordered_map<std::string, int> bin_offsets;
    int curr_offset = 0;
    for (auto i = 0u; i < names.size(); i++) {
        bin_offsets[names[i]] = curr_offset;
        curr_offset = bins[i];
    }
    // Sort selections so we can iterate and match to a bin without with a two
    // ptr approach, rather than doing o(logN) searches for bin each time Can't
    // sort in place due to it being in R memory land if passed from
    // NumericVector
    std::vector<double> sorted_selection{selection.begin(), selection.end()};
    std::sort(sorted_selection.begin(), sorted_selection.end());

    // holds the current integer selection
    auto selection_idx = 0u;
    // int offset = 0;
    std::unordered_map<int, std::string> selection_to_bin;
    // hold a mapping from selection to bin
    // do this step to keep original selection ordering
    // bin_idx holds which matrix we are creating a selection mask for
    for (auto bin_idx = 0u; bin_idx < bins.size(); bin_idx++) {
        while ((selection_idx < selection.size()) &&
               (sorted_selection[selection_idx] <= bins[bin_idx])) {
            std::string curr_name = names[bin_idx];
            selection_to_bin[static_cast<int>(
                sorted_selection[selection_idx])] = curr_name;
            selection_idx++;
        }
    }
    // Add these in original order to res

    for (auto& sel : selection) {
        int selection_int = static_cast<int>(sel);
        std::string curr_bin = selection_to_bin[selection_int];
        // Also add this to names_order if not already present
        if (res.find(curr_bin) == res.end()) {
            names_order.push_back(curr_bin);
        }
        int offset = bin_offsets[curr_bin];
        res[curr_bin].push_back(selection_int - offset);
    }
    return res;
}

std::unordered_map<std::string, std::vector<std::string>>
subset_kernel_character(std::span<const char* const> selection,
                        std::vector<std::span<const char* const>> dims,
                        std::span<const char* const> names,
                        std::vector<std::string>& names_order) {
    std::unordered_map<std::string, std::set<std::string>> dim_names;
    std::set<std::string> all_features;
    // Create set of all row/col names
    // One as a long set to ensure that we can validate our selection
    // Another as a hash map so we can see whether to throw an element into a
    // matrices selection
    for (auto mat_idx = 0u; mat_idx < names.size(); mat_idx++) {
        std::span<const char* const> dim = dims[mat_idx];
        for (std::size_t dim_idx = 0; dim_idx < dim.size(); dim_idx++) {
            all_features.insert(dim[dim_idx]);
            dim_names[names[mat_idx]].insert(dim[dim_idx]);
        }
    }
    for (auto p : selection) {
        if (!all_features.contains(p)) {
            stop("row/col names found in selection that do not exist in "
                 "matrices");
        }
    }

    std::unordered_map<std::string, std::vector<std::string>> res;
    // Build return map by looping through every selection and seeing if they
    // exist dim_names.  Add ordering to names_order if we haven't seen the dim yet.
    std::unordered_set<std::string> seen_names;
    for (auto sel : selection) {
        std::string sel_str(sel);
        for (auto& dim_name : dim_names) {
            if (dim_name.second.contains(sel_str)) {
                // If we haven't seen this matrix name before, add it to the
                // names_order
                if (seen_names.find(dim_name.first) == seen_names.end()) {
                    names_order.push_back(dim_name.first);
                    seen_names.insert(dim_name.first);
                }
                res[dim_name.first].push_back(sel_str);
            }
        }
    }
    return res;
}
