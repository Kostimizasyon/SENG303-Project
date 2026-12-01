#ifndef SORTING_H
#define SORTING_H

#include <vector>

int partition(std::vector<double>& arr, int low, int high);
void quick_sort(std::vector<double>& arr, int low, int high);

void merge(std::vector<double>& arr, int left, int mid, int right);
void merge_sort(std::vector<double>& arr, int left, int right);

#endif // SORTING_H
