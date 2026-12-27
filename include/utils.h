#pragma once
#include <vector>
#include <unordered_map>
#include <utility>

#include "data.h"

using namespace std;

// convex hull
double cross_product(
    const pair<int, int> &O,
    const pair<int, int> &A,
    const pair<int, int> &B
);

double compute_convex_hull_area(vector<pair<int, int>> &pts);

// A*
vector<Point> astar(
    const Grid &env,
    const vector<vector<vector<int>>> &occupancy,
    int start_code,
    int target_code,
    int net_id
);

// random position
int random_empty_position(
    const Grid &grid,
    const unordered_map<int, int> &used_points
);

int random_empty_position(
    const Grid &grid,
    const unordered_map<int, int> &used_points,
    int center_code,
    double sigma = 3.0
);

// visualize
void visualize_grid(const Individual &best, const Grid &grid);
