#include <iostream>
#include <vector>
#include <queue>
#include <cmath>
#include <algorithm>
#include <random>
#include <limits>
#include <map>

#include "data.h"
#include "utils.h"

using namespace std;

// ==================== convex hull ====================

double cross_product(const pair<int,int>& O, const pair<int,int>& A, const pair<int,int>& B) {
    return (double)(A.first - O.first) * (B.second - O.second) -
           (double)(A.second - O.second) * (B.first - O.first);
}

double compute_convex_hull_area(vector<pair<int,int>>& pts) {
    if (pts.size() < 3) return 0.0;
    sort(pts.begin(), pts.end());
    pts.erase(unique(pts.begin(), pts.end()), pts.end());
    int n = pts.size();
    if (n < 3) return 0.0;

    vector<pair<int,int>> hull(2 * n);
    int k = 0;
    for (int i = 0; i < n; ++i) {
        while (k >= 2 && cross_product(hull[k - 2], hull[k - 1], pts[i]) <= 0) k--;
        hull[k++] = pts[i];
    }
    for (int i = n - 2, t = k + 1; i >= 0; --i) {
        while (k >= t && cross_product(hull[k - 2], hull[k - 1], pts[i]) <= 0) k--;
        hull[k++] = pts[i];
    }
    hull.resize(k - 1);

    double area = 0.0;
    for (size_t i = 0; i < hull.size(); ++i) {
        size_t j = (i + 1) % hull.size();
        area += (double)hull[i].first * hull[j].second;
        area -= (double)hull[j].first * hull[i].second;
    }
    return abs(area) / 2.0;
}

// ==================== A* ====================

vector<Point> astar(
    const Grid &env,
    const vector<vector<vector<int>>> &occupancy,
    int start_code,
    int target_code,
    int net_id
) {
    Point start = env.decode(start_code);
    Point goal = env.decode(target_code);

    auto heuristic = [&](int x, int y, int z) {
        return abs(x - goal.x) + abs(y - goal.y) + abs(z - goal.z);
    };

    using Node = pair<int, int>; // {f_score, encoded_pos}
    priority_queue<Node, vector<Node>, greater<Node>> open_set;

    int total_nodes = env.Lx * env.Ly * 2;
    vector<int> g_score(total_nodes, numeric_limits<int>::max());
    vector<int> came_from(total_nodes, -1);

    g_score[start_code] = 0;
    open_set.push({heuristic(start.x, start.y, start.z), start_code});

    while (!open_set.empty()) {
        auto [f, curr_code] = open_set.top();
        open_set.pop();

        if (curr_code == target_code) {
            vector<Point> path;
            for (int c = curr_code; c != -1; c = came_from[c]) {
                path.push_back(env.decode(c));
            }
            reverse(path.begin(), path.end());
            return path;
        }

        Point curr = env.decode(curr_code);
        vector<tuple<int,int,int>> moves;

        if (curr.z == 0) {
            moves = {{1, 0, 0}, {-1, 0, 0}, {0, 0, 1}};
        } else {
            moves = {{0, 1, 0}, {0, -1, 0}, {0, 0, -1}};
        }

        for (auto [dx, dy, dz] : moves) {
            int nx = curr.x + dx;
            int ny = curr.y + dy;
            int nz = curr.z + dz;
            if (!env.is_inside_grid(nx, ny, nz)) continue;

            int occ = occupancy[nz][nx][ny];
            int next_code = env.encode(nx, ny, nz);
            // if (occ != 0 && occ != net_id && next_code != target_code) continue;
            if (occ != 0 && next_code != target_code) continue;

            int tentative_g = g_score[curr_code] + 1;
            if (tentative_g < g_score[next_code]) {
                came_from[next_code] = curr_code;
                g_score[next_code] = tentative_g;
                open_set.push({tentative_g + heuristic(nx, ny, nz), next_code});
            }
        }
    }
    return {};
}


// ==================== visualize ====================

void visualize_grid(const Individual &best, const Grid &grid)
{
    auto occupancy = grid.obstacles;
    vector<vector<vector<char>>> symbol(2, vector<vector<char>>(grid.Lx, vector<char>(grid.Ly, '.')));

    for(int z = 0 ; z < 2 ; z++)
    {
        for(int x = 0 ; x < grid.Lx ; x++)
        {
            for(int y = 0 ; y < grid.Ly ; y++)
            {
                if(grid.obstacles[z][x][y] == -1)
                {
                    symbol[z][x][y] = 'X';
                }
            }
        }
    }

    for(const auto &seg : best.segments)
    {
        vector<Point> path = astar(grid, occupancy, seg.p, seg.q, seg.net_id);
        char net_char = (seg.net_id < 10) ? ('0' + seg.net_id) : ('A' + seg.net_id - 10);

        for(const auto &pt : path)
        {
            occupancy[pt.z][pt.x][pt.y] = seg.net_id;
            symbol[pt.z][pt.x][pt.y] = net_char;
        }
        Point p = grid.decode(seg.p);
        Point q = grid.decode(seg.q);
        if(best.point_connect_count.at(seg.p) == 1) symbol[p.z][p.x][p.y] = 'S';
        else symbol[p.z][p.x][p.y] = '*';

        if(best.point_connect_count.at(seg.q) == 1) symbol[q.z][q.x][q.y] = 'E';
        else symbol[q.z][q.x][q.y] = '*';
    }

    auto print_layer = [&](int z, const string& title) {
        cout << "\n=== " << title << " ===\n";
        cout << "   ";
        for (int y = 0 ; y < grid.Ly ; y++) cout << (y % 10) << " ";
        cout << "\n";
        for(int x = 0 ; x < grid.Lx ; x++)
        {
            cout << (x < 10 ? " " : "") << x << " ";
            for(int y = 0 ; y < grid.Ly ; y++)
            {
                cout << symbol[z][x][y] << " ";
            }
            cout << "\n";
        }
    };

    print_layer(0, "Layer 0 (Horizontal)");
    print_layer(1, "Layer 1 (Vertical)");

    cout << "\n=== Combined 2D View (X: Obstacle, #: Cross/Both Layers, S/E: Fixed Port) ===\n";
    cout << "   ";
    for (int y = 0 ; y < grid.Ly ; y++) cout << (y % 10) << " ";
    cout << "\n";
    for(int x = 0 ; x < grid.Lx ; x++)
    {
        cout << (x < 10 ? " " : "") << x << " ";
        for(int y = 0 ; y < grid.Ly ; y++)
        {
            char c0 = symbol[0][x][y];
            char c1 = symbol[1][x][y];
            char out = '.';
            if (c0 == 'S' || c1 == 'S') out = 'S';
            else if (c0 == 'E' || c1 == 'E') out = 'E';
            else if (c0 == '*' || c1 == '*') out = '*';
            else if (c0 == 'X' || c1 == 'X') out = 'X';
            else if (c0 != '.' && c1 != '.' && c0 != c1) out = '#';
            else if (c0 != '.') out = c0;
            else if (c1 != '.') out = c1;
            cout << out << " ";
        }
        cout << "\n";
    }
}


// ==================== random position ====================

int random_empty_position(
    const Grid &grid,
    const unordered_map<int, int> &used_points
)
{
    uniform_int_distribution<int> x_dist(0, grid.Lx - 1);
    uniform_int_distribution<int> y_dist(0, grid.Ly - 1);
    uniform_int_distribution<int> z_dist(0, 1);

    int x, y, z, code;
    do
    {
        x = x_dist(gen);
        y = y_dist(gen);
        z = z_dist(gen);
        code = grid.encode(x, y, z);
    } while (grid.obstacles[z][x][y] != 0 || used_points.count(code) > 0);

    return code;
}

int random_empty_position(
    const Grid &grid,
    const unordered_map<int, int> &used_points,
    int center_code,
    double sigma
)
{
    Point center = grid.decode(center_code);
    normal_distribution<double> x_dist(center.x, sigma);
    normal_distribution<double> y_dist(center.y, sigma);
    uniform_int_distribution<int> z_dist(0, 1);

    int max_tries = 100;
    for (int t = 0; t < max_tries; ++t)
    {
        int x = (int)round(x_dist(gen));
        int y = (int)round(y_dist(gen));
        int z = z_dist(gen);

        if (grid.is_inside_grid(x, y, z) && grid.obstacles[z][x][y] == 0)
        {
            int code = grid.encode(x, y, z);
            if (used_points.count(code) == 0)
            {
                return code;
            }
        }
    }

    return random_empty_position(grid, used_points);
}
