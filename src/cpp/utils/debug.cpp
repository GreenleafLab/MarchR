#include <Rcpp.h>

#include <span>
#include <string>

template <typename T>
static void print_elements_with_name(std::span<T> item_span, std::string name) {
    char buffer[100];
    Rcpp::Rcout << "Object name: " << name << "\n";
    for (int i = 0; i < item_span.size(); i++) {
        Rcpp::Rcout << item_span[i] << ", ";
    }
    Rcpp::Rcout << "\n";
}