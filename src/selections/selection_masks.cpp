// Copyright 2025 BPCellsProjects contributors
// Licensed under the Apache License, Version 2.0 <LICENSE-APACHE or
// https://www.apache.org/licenses/LICENSE-2.0> or the MIT license
// <LICENSE-MIT or https://opensource.org/licenses/MIT>, at your
// option. This file may not be copied, modified, or distributed
// except according to those terms.

#include <algorithm>
#include <span>
#include <string>
#include <unordered_map>
#include <vector>

// Generate a selection mask for each matrix from a flattened logical selection
// vector.
//
// @param selection A flattened integer span indicating selected rows/features
// (non-zero for selected).
// @param dims An integer span specifying the number of rows/features in each
// matrix. Order aligns with `selection`.
// @param names A span of const char pointers holding the names for each matrix.
//
// @return An unordered map mapping matrix names to integer vectors representing
// selection masks (0/1 for each feature).
std::unordered_map<std::string, std::vector<int>> subset_kernel_logical(
    std::span<const int> selection, std::span<const int> dims,
    std::span<const char* const> names) 
{
    std::unordered_map<std::string, std::vector<int>> res;
    // Running start index
    std::size_t offset = 0;
    for (std::size_t i = 0; i < dims.size(); i++) {
        // Number of rows in current matrix
        std::size_t len = dims[i];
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
    return res;
}

// Generate a selection mask for each matrix from a flattened integer selection
// vector.
//
// @param selection A flattened integer span indicating selected rows/features.
// @param dims An integer span specifying the number of rows/features in each
// matrix. Order aligns with `selection`.
// @param names A span of const char pointers holding the names for each matrix.
//
// @return An unordered map mapping matrix names to integer vectors representing
// selection masks.
std::unordered_map<std::string, std::vector<int>> subset_kernel_integer(
    std::span<const double> selection, std::span<const int> dims,
    std::span<const char* const> names) 
{
    std::unordered_map<std::string, std::vector<int>> res;

    // bins[n-1, n] holds the start and end position of indices held across the names
    std::vector<int> bins(dims.size());
    int start = 0;
    for (int i = 0; i < dims.size(); i++) {
        bins[i] = start + dims[i];
        start = bins[i];
    }

    // Create a bin offset map
    // Used to correct the indices from global concat matrix, to individual matrix indices
    std::unordered_map<std::string, int> bin_offsets;
    int curr_offset = 0;
    for (int i = 0; i < names.size(); i++) {
        bin_offsets[names[i]] = curr_offset;
        curr_offset = bins[i];
    }
    // Sort selections so we can iterate and match to a bin without with a two ptr approach, 
    // rather than doing o(logN) searches for bin each time
    // Can't sort in place due to it being in R memory land if passed from NumericVector
    std::vector<double> sorted_selection{selection.begin(), selection.end()};
    std::sort(sorted_selection.begin(), sorted_selection.end());

    // holds the current integer selection
    int selection_idx = 0;
    // int offset = 0;
    std::unordered_map<int, std::string> selection_to_bin;
    // hold a mapping from selection to bin
    // do this step to keep original selection ordering
    // bin_idx holds which matrix we are creating a selection mask for
    for (int bin_idx = 0; bin_idx < bins.size(); bin_idx++) {
        while ((selection_idx < selection.size()) && (sorted_selection[selection_idx] <= bins[bin_idx])) {
            std::string curr_name = names[bin_idx];
            selection_to_bin[static_cast<int>(sorted_selection[selection_idx])] = curr_name;
            selection_idx++;
        }
    }

    // Add these in non-sorted order to res
    for (auto& sel: selection) {
        int selection_int = static_cast<int>(sel);
        std::string curr_bin = selection_to_bin[selection_int];
        int offset = bin_offsets[curr_bin];
        res[curr_bin].push_back(selection_int - offset);
    }
    return res;
}
