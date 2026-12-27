#pragma once
#include <iostream>
#include <vector>
#include <queue>
#include <cmath>
#include <algorithm>
#include <random>
#include <limits>
#include <map>
#include <unordered_map>

using namespace std;

inline random_device rd;
inline mt19937 gen(rd());
inline uniform_real_distribution<float> prob_distribution(0.0f, 1.0f);
inline uniform_real_distribution<double> x_distribution(-512.0, nextafter(511.0, 512.0));
inline uniform_int_distribution<int> point_distribution(0, 99);


struct Point
{
    int x, y, z; // z==0 = row-only z==1 = col-only
    bool operator==(const Point &other) const
    {
        return x == other.x && y == other.y && z == other.z;
    }
};

struct Segment
{
    int p;
    int q;
    int net_id;
};

struct Individual
{
    vector<Segment> segments;
    unordered_map<int, int> point_connect_count;
    // point = x + Lx*y + Lx*Ly*z
    // point connect count == 1 -> start point or end point(V:swap split X:change merge)
    // point connect count == 2 -> middle point(V:swap change split merge)
    // point connect count > 2 -> multi-connection point(V:swap change split X:merge)
    double fitness_value;
    int unconnected_count;
    int path_length;
    double convex_hull_area;
};

struct Grid
{
    int Lx, Ly;
    // obstacles[level=z][x][y] == 0 -> empty
    // obstacles[level=z][x][y] == -1 -> obstacle or machine
    vector<vector<vector<int>>> obstacles;

    int encode(int x, int y, int z) const
    {
        return x + Lx * y + Lx * Ly * z;
    }
    int encode(const Point &point) const
    {
        return encode(point.x, point.y, point.z);
    }
    Point decode(int code) const
    {
        int z = code / (Lx * Ly);
        code %= (Lx * Ly);
        int y = code / Lx;
        int x = code % Lx;
        return {x, y, z};
    }
    bool is_inside_grid(int x, int y, int z) const
    {
        return x >= 0 && x < Lx && y >= 0 && y < Ly && (z == 0 || z == 1);
    }
    bool is_inside_grid(const Point &point) const
    {
        return is_inside_grid(point.x, point.y, point.z);
    }
    void add_machine(int x, int y, int l, int w)
    {
        for(int i = 0 ; i < l ; i++)
        {
            for(int j = 0 ; j < w ; j++)
            {
                if(!is_inside_grid(x+i, y+j, 0)) continue;

                obstacles[0][x+i][y+j] = -1;
                obstacles[1][x+i][y+j] = -1;
            }
        }
    }
};
