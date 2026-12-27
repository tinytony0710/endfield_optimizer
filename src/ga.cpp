#include <iostream>
#include <vector>
#include <queue>
#include <cmath>
#include <algorithm>
#include <random>
#include <limits>
#include <map>

#include "data.h"
#include "config.h"
#include "utils.h"

using namespace std;


// ============================== fitness ===============================

double fitness(Individual &individual, const Grid &grid)
{
    auto occupancy = grid.obstacles;
    int total_length = 0;
    int unconnected = 0;
    vector<pair<int, int>> used_points_2d;

    for(int x = 0 ; x < grid.Lx ; x++)
    {
        for(int y = 0 ; y < grid.Ly ; y++)
        {
            if(grid.obstacles[0][x][y] == -1 || grid.obstacles[1][x][y] == -1)
            {
                used_points_2d.push_back({x, y});
            }
        }
    }

    for(const auto &seg : individual.segments)
    {
        vector<Point> path = astar(grid, occupancy, seg.p, seg.q, seg.net_id);
        if(path.empty())
        {
            unconnected++;
        }
        else
        {
            total_length += path.size();
            for(const auto &pt : path)
            {
                occupancy[pt.z][pt.x][pt.y] = seg.net_id;
                used_points_2d.push_back({pt.x, pt.y});
            }
        }
    }

    double hull_area = compute_convex_hull_area(used_points_2d);
    double unconnected_penalty = 1000.0;
    double segment_penalty = 2.0;

    individual.path_length = total_length;
    individual.unconnected_count = unconnected;
    individual.convex_hull_area = hull_area;
    individual.fitness_value = total_length + hull_area
                    + unconnected * unconnected_penalty
                    + individual.segments.size() * segment_penalty;
    return individual.fitness_value;
}

// ============================== initialize ===============================

void initialize(
    vector<Individual> &population,
    const int population_size,
    const Grid &grid,
    const vector<vector<vector<int>>> &nets // [[[start points],[end points]], ...]
)
{
    population.resize(population_size);

    for(int p = 0 ; p < population_size ; p++)
    {
        auto &segments = population[p].segments;
        auto &point_connect_count = population[p].point_connect_count;

        for(int net_id = 1 ; net_id <= (int)nets.size() ; net_id++)
        {
            const auto &start_points = nets[net_id-1][0];
            const auto &end_points = nets[net_id-1][1];

            if(start_points.size() == 1 && end_points.size() == 1)
            {
                segments.push_back({start_points[0], end_points[0], net_id});
                point_connect_count[start_points[0]]++;
                point_connect_count[end_points[0]]++;
            }
            else
            {
                int mid_front = random_empty_position(grid, point_connect_count);
                point_connect_count[mid_front] = 0;
                int mid_back = random_empty_position(grid, point_connect_count);
                point_connect_count[mid_back] = 0;
                for(int i = 0 ; i < (int)start_points.size() ; i++)
                {
                    segments.push_back({start_points[i], mid_front, net_id});
                    point_connect_count[start_points[i]]++;
                    point_connect_count[mid_front]++;
                }
                for(int i = 0 ; i < (int)end_points.size() ; i++)
                {
                    segments.push_back({mid_back, end_points[i], net_id});
                    point_connect_count[mid_back]++;
                    point_connect_count[end_points[i]]++;
                }
                segments.push_back({mid_front, mid_back, net_id});
                point_connect_count[mid_front]++;
                point_connect_count[mid_back]++;
            }
        }
        shuffle(segments.begin(), segments.end(), gen);
    }
}

// ============================== parent selection ===============================

void parent_select(
    const vector<Individual> &population,
    vector<int> &parent_indices,
    int tournament_size = 2
)
{
    int population_size = population.size();
    parent_indices.clear();
    parent_indices.resize(population_size);
    uniform_int_distribution<int> dis_n(0, population_size-1);

    for(int i = 0 ; i < population_size ; i++)
    {
        int best = dis_n(gen);
        for(int t = 1 ; t < tournament_size ; t++)
        {
            int candidate = dis_n(gen);
            if(population[candidate].fitness_value < population[best].fitness_value)
            {
                best = candidate;
            }
        }
        parent_indices[i] = best;
    }
}

// ============================== crossover ===============================
// nets-level crossover

void crossover(
    const vector<Individual>& population,
    const vector<int> &parent_indices,
    vector<Individual> &offsprings,
    float cross_prob
)
{
    int population_size = population.size();
    offsprings.resize(population_size);

    for(int pi = 0, pj = 1 ; pj < population_size ; pi += 2, pj += 2)
    {
        const auto &mom = population[parent_indices[pi]];
        const auto &dad = population[parent_indices[pj]];

        if(prob_distribution(gen) > cross_prob)
        {
            offsprings[pi] = mom;
            offsprings[pj] = dad;
            continue;
        }

        // collect nets from mom and dad
        unordered_map<int, vector<Segment>> mom_nets, dad_nets;
        for(const auto &s : mom.segments) mom_nets[s.net_id].push_back(s);
        for(const auto &s : dad.segments) dad_nets[s.net_id].push_back(s);

        // randonly pick in between
        auto &segments1 = offsprings[pi].segments;
        auto &segments2 = offsprings[pj].segments;
        segments1.clear();
        segments2.clear();
        for(const auto &[net_id, _] : mom_nets)
        {
            if(prob_distribution(gen) < 0.5f)
            {
                segments1.insert(segments1.end(), mom_nets[net_id].begin(), mom_nets[net_id].end());
                segments2.insert(segments2.end(), dad_nets[net_id].begin(), dad_nets[net_id].end());
            }
            else
            {
                segments2.insert(segments2.end(), mom_nets[net_id].begin(), mom_nets[net_id].end());
                segments1.insert(segments1.end(), dad_nets[net_id].begin(), dad_nets[net_id].end());
            }
        }

        // reorder
        shuffle(segments1.begin(), segments1.end(), gen);
        shuffle(segments2.begin(), segments2.end(), gen);

        // recorde connection count
        offsprings[pi].point_connect_count.clear();
        offsprings[pj].point_connect_count.clear();
        for(const auto &s : segments1)
        {
            offsprings[pi].point_connect_count[s.p]++;
            offsprings[pi].point_connect_count[s.q]++;
        }
        for(const auto &s : segments2)
        {
            offsprings[pj].point_connect_count[s.p]++;
            offsprings[pj].point_connect_count[s.q]++;
        }
    }
}

// ============================== mutation ===============================
// swap segment order, change point position, split segment, merge segment

void mutate(
    vector<Individual> &offsprings,
    const Grid &grid,
    float mut_prob,
    float split_prob = 0.5,
    float merge_prob = 0.5
)
{
    for(int p = 0 ; p < (int)offsprings.size() ; p++)
    {
        if(prob_distribution(gen) > mut_prob) continue;

        auto &segments = offsprings[p].segments;
        auto &point_connect_count = offsprings[p].point_connect_count;
        uniform_int_distribution<int> index_dist(0, segments.size()-1);

        // swap order
        int i = index_dist(gen);
        int j = index_dist(gen);
        swap(segments[i], segments[j]);

        // change position
        for(int i = 0 ; i < (int)segments.size() ; i++)
        {
            if(prob_distribution(gen) > 0.5f) continue;

            if(point_connect_count[segments[i].p] >= 2)
            {
                int old_point = segments[i].p;
                int new_point = random_empty_position(grid, point_connect_count, old_point);
                for(int j = 0 ; j < (int)segments.size() ; j++)
                {
                    if(segments[j].p == old_point)
                    {
                        segments[j].p = new_point;
                    }
                    if(segments[j].q == old_point)
                    {
                        segments[j].q = new_point;
                    }
                }
                point_connect_count[new_point] = point_connect_count[old_point];
                point_connect_count.erase(old_point);
            }
            else if(point_connect_count[segments[i].q] >= 2)
            {
                int old_point = segments[i].q;
                int new_point = random_empty_position(grid, point_connect_count, old_point);
                for(int j = 0 ; j < (int)segments.size() ; j++)
                {
                    if(segments[j].p == old_point)
                    {
                        segments[j].p = new_point;
                    }
                    if(segments[j].q == old_point)
                    {
                        segments[j].q = new_point;
                    }
                }
                point_connect_count[new_point] = point_connect_count[old_point];
                point_connect_count.erase(old_point);
            }
        }

        // split
        if(prob_distribution(gen) < split_prob)
        {
            int idx = index_dist(gen);
            Segment original = segments[idx];
            Point p = grid.decode(original.p);
            Point q = grid.decode(original.q);
            int mid = grid.encode((p.x+q.x)/2, (p.y+q.y)/2, (p.z+q.z)/2);
            mid = random_empty_position(grid, point_connect_count, mid);
            Segment seg1 = {original.p, mid, original.net_id};
            Segment seg2 = {mid, original.q, original.net_id};
            if(prob_distribution(gen) < 0.5f)
            {
                segments[idx] = seg1;
                segments.push_back(seg2);
            }
            else
            {
                segments[idx] = seg2;
                segments.push_back(seg1);
            }
            point_connect_count[mid] = 2;
        }

        // merge
        if(prob_distribution(gen) < merge_prob)
        {
            int idx = index_dist(gen);
            if(point_connect_count[segments[idx].p] == 2)
            {
                int target_point = segments[idx].p;
                for(int i = 0 ; i < (int)segments.size() ; i++)
                {
                    if(segments[i].q == target_point)
                    {
                        segments[idx].p = segments[i].p;
                        segments.erase(segments.begin()+i);
                        break;
                    }
                }
                point_connect_count.erase(target_point);
            }
            else if(point_connect_count[segments[idx].q] == 2)
            {
                int target_point = segments[idx].q;
                for(int i = 0 ; i < (int)segments.size() ; i++)
                {
                    if(segments[i].p == target_point)
                    {
                        segments[idx].q = segments[i].q;
                        segments.erase(segments.begin()+i);
                        break;
                    }
                }
                point_connect_count.erase(target_point);
            }
        }
    }
}

// ==================== 7. 主程式 (main - 固定測資) ====================

void GA(Configuration &config)
{
    int     population_size = config.population_size;
    int     num_generations = config.num_generations;
    float   cross_prob = config.cross_prob;
    float   mut_prob = config.mut_prob;
    bool    debug = config.debug;



    // Grid grid;
    // grid.Lx = 20;
    // grid.Ly = 20;
    // grid.obstacles = vector<vector<vector<int>>>(2, vector<vector<int>>(grid.Lx, vector<int>(grid.Ly, 0)));

    // for(int x = 8 ; x <= 10 ; x++)
    // {
    //     for(int y = 8 ; y <= 10 ; y++)
    //     {
    //         grid.obstacles[0][x][y] = -1;
    //         grid.obstacles[1][x][y] = -1;
    //     }
    // }

    // // 固定測資: 2 條不同的 net (net_id = 1, 2)
    // vector<vector<vector<int>>> nets = {
    //     {{grid.encode(1, 1, 0)}, {grid.encode(18, 18, 0)}},
    //     {{grid.encode(1, 18, 0)}, {grid.encode(18, 1, 0), grid.encode(9, 1, 0)}}
    // };
    Grid grid;
    grid.Lx = 49; // x: 上下 (row)
    grid.Ly = 49; // y: 左右 (col)
    grid.obstacles = vector<vector<vector<int>>>(2, vector<vector<int>>(grid.Lx, vector<int>(grid.Ly, 0)));


    // --- 障礙物配置 (由上到下，左半邊) ---
    // 1. 頂部灌裝/協議核心 (左半邊邊緣)
    grid.add_machine(1, 18, 4, 6);    // Top_Main (4x6)

    // 2. 中央灰框 (左半邊核心區域)
    grid.add_machine(7, 17, 10, 9);

    // 3. 左上階梯狀小機器 (3x3)
    grid.add_machine(5, 11, 3, 3);    // Plastic (塑形機)
    grid.add_machine(6, 7,  3, 3);    // Refine_Top_Mid (精煉爐)
    grid.add_machine(8, 2,  3, 3);    // Refine_Top_Left (精煉爐)
    grid.add_machine(9, 14, 2, 2);    // 供電樁 (灰)

    // 4. 中段大型研磨機 (4x6)
    grid.add_machine(13, 1, 4, 6);    // Grind_Mid_L
    grid.add_machine(13, 8, 4, 6);    // Grind_Mid_R

    // 5. 供電樁 (中段下方左側)
    grid.add_machine(18, 2, 2, 2);

    // 6. 中下排 4 台粉碎機 (3x3)
    grid.add_machine(21, 1,  3, 3);   // Crush_1
    grid.add_machine(21, 4,  3, 3);   // Crush_2
    grid.add_machine(21, 7,  3, 3);   // Crush_3
    grid.add_machine(21, 10, 3, 3);   // Crush_4

    // 7. 中央下方大型研磨機 (4x6)
    grid.add_machine(20, 15, 4, 6);   // Grind_Bot

    // 8. 最下排 6 台機器 (3x3)
    grid.add_machine(26, 1,  3, 3);   // Refine_B1
    grid.add_machine(26, 4,  3, 3);   // Refine_B2
    grid.add_machine(26, 7,  3, 3);   // Refine_B3
    grid.add_machine(26, 10, 3, 3);   // Refine_B4
    grid.add_machine(26, 14, 3, 3);   // Crush_B1 (黃/藍料)
    grid.add_machine(26, 18, 3, 3);   // Crush_B2 (紅料)

    // --- 固定測資: 左半邊的所有管線 (nets) ---
    // 格式: { {起點們...}, {終點們...} }// --- 固定測資: 左半邊的所有管線 (nets) ---
    // 規則：只有以「匯流 / 分流」實體相連的才算同一個 net；接同一台機器但沒相連的，拆成不同 net
    vector<vector<vector<int>>> nets = {
        // --- 1. 底部 4 台精煉爐 -> 各自直連中下排 4 台粉碎機 (4 條獨立 1對1) ---
        { { grid.encode(26, 2, 0) },  { grid.encode(23, 2, 0) } },
        { { grid.encode(26, 5, 0) },  { grid.encode(23, 5, 0) } },
        { { grid.encode(26, 8, 0) },  { grid.encode(23, 8, 0) } },
        { { grid.encode(26, 11, 0) }, { grid.encode(23, 11, 0) } },

        // --- 2. 中下排 4 台粉碎機 -> 中段兩台大型研磨機 (各自獨立 1對1) ---
        { { grid.encode(21, 2, 0) },  { grid.encode(16, 3, 0) } },
        { { grid.encode(21, 5, 0) },  { grid.encode(16, 5, 0) } },
        { { grid.encode(21, 8, 0) },  { grid.encode(16, 10, 0) } },
        { { grid.encode(21, 11, 0) }, { grid.encode(16, 12, 0) } },

        // --- 3. 左下 Crush_B1 -> 真正「分流」進 Grind_Mid_R 的兩個入口 (1對2) ---
        { { grid.encode(26, 15, 0) }, { grid.encode(16, 9, 0), grid.encode(16, 11, 0) } },

        // --- 4. 左下 Crush_B1/B2 -> 中央下方 Grind_Bot (兩條獨立 1對1) ---
        { { grid.encode(26, 16, 0) }, { grid.encode(23, 17, 0) } },
        { { grid.encode(26, 19, 0) }, { grid.encode(23, 19, 0) } },

        // --- 5. 中段 Grind_Mid_L -> Refine_Top_Left (1對1) ---
        { { grid.encode(13, 3, 0) },  { grid.encode(10, 3, 0) } },

        // --- 6. 中段 Grind_Mid_R -> 真正「分流」給 Refine_Top_Mid 與 Plastic (1對2) ---
        { { grid.encode(13, 10, 0) }, { grid.encode(8, 8, 0), grid.encode(7, 12, 0) } },

        // --- 7. 左上 Plastic -> 頂部灌裝機 Top_Main (1對1) ---
        { { grid.encode(5, 12, 0) },  { grid.encode(4, 19, 0) } },

        // --- 8. 中央下方 Grind_Bot -> 繞過中央灰框 -> 頂部灌裝機 Top_Main (1對1) ---
        { { grid.encode(20, 17, 0) }, { grid.encode(4, 21, 0) } }
    };




    vector<Individual> population;
    vector<Individual> offspring;
    vector<int> parent_indices;

    initialize(population, population_size, grid, nets);
    visualize_grid(population[0], grid);
    for(auto &individual : population)
    {
        fitness(individual, grid);
    }

    for(int g = 0 ; g < num_generations ; g++)
    {
        // parent select
        parent_select(population, parent_indices, 2);

        // crossover
        crossover(population, parent_indices, offspring, cross_prob);

        // mutate
        mutate(offspring, grid, mut_prob);

        for(auto &individual : offspring)
        {
            fitness(individual, grid);
        }

        // survivor select
        vector<Individual> pool = population;
        pool.insert(pool.end(), offspring.begin(), offspring.end());
        nth_element(
            pool.begin(), pool.begin()+population_size, pool.end(),
            [](const auto &a, const auto &b) {
                return a.fitness_value < b.fitness_value;
        });
        population.assign(pool.begin(), pool.begin()+population_size);

        if(debug && g % 10 == 0)
        {
            visualize_grid(population[0], grid);
            cout << "Gen " << g
                 << " | Best Fitness: " << population[0].fitness_value
                 << " (Len: " << population[0].path_length
                 << ", Area: " << population[0].convex_hull_area
                 << ", Segs: " << population[0].segments.size()
                 << ", Unconn: " << population[0].unconnected_count << ")\n";
        }
    }
    visualize_grid(population[0], grid);
    cout << "Best Fitness: " << population[0].fitness_value
        << " (Len: " << population[0].path_length
        << ", Area: " << population[0].convex_hull_area
        << ", Segs: " << population[0].segments.size()
        << ", Unconn: " << population[0].unconnected_count << ")\n";
}