// Independent certificate: choose an axis with at most seven occupied runs and
// grow stacks above a connected footprint. Coordinates refer to lower corners.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using P2 = std::array<int,2>;
using P3 = std::array<int,3>;
using Footprint = std::vector<P2>;
using Solid = std::vector<P3>;
using Mask = unsigned;
constexpr std::array<P2,4> normals = {{{-1,0},{1,0},{0,-1},{0,1}}};

int weight(Mask m) {
    int total = 0;
    for (; m; m &= m-1) ++total;
    return total;
}

template <std::size_t D>
void normalize(std::vector<std::array<int,D>>& points) {
    auto origin = points.front();
    for (auto& p: points)
        for (std::size_t a=0; a<D; ++a) origin[a] = std::min(origin[a],p[a]);
    for (auto& p: points)
        for (std::size_t a=0; a<D; ++a) p[a] -= origin[a];
    std::sort(points.begin(), points.end());
}

Footprint canonical_footprint(const Footprint& f) {
    Footprint best;
    for (int a: {0,1}) for (int s: {-1,1}) for (int t: {-1,1}) {
        Footprint g;
        for (P2 p: f) g.push_back({s*p[a],t*p[1-a]});
        normalize(g);
        if (best.empty() || g<best) best=g;
    }
    return best;
}

std::set<Footprint> extend(const std::set<Footprint>& shapes) {
    std::set<Footprint> result;
    for (const auto& f: shapes) for (P2 p: f) for (P2 v: normals) {
        P2 q{p[0]+v[0],p[1]+v[1]};
        if (std::find(f.begin(),f.end(),q) == f.end()) {
            auto g=f;
            g.push_back(q);
            result.insert(canonical_footprint(g));
        }
    }
    return result;
}

Solid canonical_solid(const Solid& candidate) {
    Solid best;
    std::array<int,3> axes{0,1,2};
    do {
        for (int signs=0; signs<8; ++signs) {
            Solid g;
            for (P3 p: candidate) {
                P3 q;
                for (int j=0; j<3; ++j)
                    q[j] = (signs & (1<<j) ? -1 : 1)*p[axes[j]];
                g.push_back(q);
            }
            normalize(g);
            if (best.empty() || g<best) best=g;
        }
    } while (std::next_permutation(axes.begin(),axes.end()));
    return best;
}

bool connected(const Solid& solid) {
    std::set<P3> missing(solid.begin(),solid.end());
    std::vector<P3> pending{solid.front()};
    missing.erase(solid.front());
    while (!pending.empty()) {
        auto p=pending.back();
        pending.pop_back();
        for (int a=0;a<3;++a) for (int delta: {-1,1}) {
            P3 q=p;
            q[a] += delta;
            if (missing.erase(q)) pending.push_back(q);
        }
    }
    return missing.empty();
}

struct Layer {
    int cells=0, perimeter=0, horizontal_pairs=0, lateral_pairs=0;
    int future_perimeter=0;
    bool valid_horizontal=true, valid_lateral=true;
    std::array<Mask,4> sides{}, paired_side_cells{};
};

using Profile = std::pair<int,int>;  // square and domino counts
using Results = std::map<Profile,std::set<Solid>>;

class StackSearch {
    const Footprint& footprint;
    Mask full;
    int max_surface, max_runs;
    std::vector<Layer> layers;
    std::vector<Mask> history;
    Results& results;

    void prepare() {
        std::vector<std::array<Mask,4>> neighbor(footprint.size());
        for (std::size_t i=0;i<footprint.size();++i) {
            for (int d=0;d<4;++d) {
                P2 q = {footprint[i][0]+normals[d][0], footprint[i][1]+normals[d][1]};
                auto it=std::find(footprint.begin(),footprint.end(),q);
                if (it != footprint.end()) neighbor[i][d] = 1u << (it-footprint.begin());
            }
        }
        for (Mask m=0;m<=full;++m) {
            auto& g=layers[m];
            g.cells=weight(m);
            // Total perimeter of future layers covering these cells must pay
            // at least two transverse boundary edges per used x and per used y.
            unsigned xs=0, ys=0;
            for (std::size_t i=0;i<footprint.size();++i) if (m & (1u<<i)) {
                xs |= 1u<<footprint[i][0];
                ys |= 1u<<footprint[i][1];
            }
            g.future_perimeter=2*(weight(xs)+weight(ys));
            for (std::size_t i=0;i<footprint.size();++i) if (m & (1u<<i)) {
                int neighbors=0;
                for (int d=0;d<4;++d) {
                    if (neighbor[i][d] & m) {
                        ++neighbors;
                        if (d%2) ++g.horizontal_pairs;
                    } else {
                        g.sides[d] |= 1u<<i;
                        ++g.perimeter;
                    }
                }
                if (neighbors>1) g.valid_horizontal=false;
            }
            for (int d=0;d<4;++d) {
                int transverse = d < 2 ? 2 : 0;
                for (std::size_t i=0;i<footprint.size();++i) if (g.sides[d] & (1u<<i)) {
                    bool before = (neighbor[i][transverse] & g.sides[d]) != 0;
                    bool after = (neighbor[i][transverse+1] & g.sides[d]) != 0;
                    if (before && after) g.valid_lateral=false;
                    if (before || after) g.paired_side_cells[d] |= 1u<<i;
                    if (after) ++g.lateral_pairs;
                }
            }
        }
    }

    void register_solid(Profile profile) {
        Solid solid;
        for (std::size_t z=0;z<history.size();++z)
            for (std::size_t i=0;i<footprint.size();++i)
                if (history[z] & (1u<<i))
                    solid.push_back({footprint[i][0],footprint[i][1],static_cast<int>(z)});
        if (connected(solid)) results[profile].insert(canonical_solid(solid));
    }

    // surface includes a top cap. Pairs counts shared in-face edges excluding
    // that provisional cap. When all components have at most two squares, each
    // such edge identifies one whole domino face.
    void visit(Mask previous, Mask penultimate, Mask used, int runs, int surface, int pairs) {
        // Once every remaining run is needed for a previously unused column,
        // columns that ended in an earlier layer cannot start again.
        Mask allowed = full;
        if (runs+layers[full & ~used].cells == max_runs) allowed = previous | (full & ~used);
        for (Mask next=allowed;next;next=(next-1)&allowed) {
            const Layer& g=layers[next];
            if ((previous && !(previous&next)) || !g.valid_lateral) continue;
            Mask enter=next & ~previous, leave=previous & ~next;
            if (!layers[enter].valid_horizontal || !layers[leave].valid_horizontal) continue;
            int new_runs=runs+layers[enter].cells;
            Mask missing=full & ~(used|next);
            if (new_runs+layers[missing].cells > max_runs) continue;
            int new_surface=surface+g.perimeter+2*layers[enter].cells;
            if (new_surface+2*layers[missing].cells+layers[missing].future_perimeter > max_surface) continue;
            int new_pairs = pairs+layers[enter].horizontal_pairs+layers[leave].horizontal_pairs
                          + g.lateral_pairs;
            bool valid=true;
            for (int d=0;d<4;++d) {
                Mask shared=layers[previous].sides[d] & g.sides[d];
                // A triplet of coplanar squares exists exactly when a square
                // has two coplanar neighbors. Test the two most recent layers.
                if (shared & (layers[previous].paired_side_cells[d] |
                              g.paired_side_cells[d] | layers[penultimate].sides[d])) {
                    valid=false;
                    break;
                }
                new_pairs += weight(shared);
            }
            if (!valid) continue;
            history.push_back(next);
            if (!missing && g.valid_horizontal) {
                int dominoes=new_pairs+g.horizontal_pairs;
                int squares=new_surface-2*dominoes;
                if (new_surface<=42 || squares==dominoes) register_solid({squares,dominoes});
            }
            if (new_surface+4<=max_surface)
                visit(next,previous,used|next,new_runs,new_surface,new_pairs);
            history.pop_back();
        }
    }

public:
    StackSearch(const Footprint& f, int surface, Results& r):
        footprint(f),full((1u<<f.size())-1),max_surface(surface),max_runs(surface/6),
        layers(full+1),results(r) { prepare(); }
    void run() { visit(0,0,0,0,0,0); }
};

int main(int argc, char** argv) {
    int cap=42;
    if (argc==2 && std::string(argv[1])=="--extended") cap=54;
    else if (argc==2 && std::string(argv[1])=="--surface60") cap=60;
    else if (argc!=1) {
        std::cerr << "Usage: projection [--extended | --surface60]\n";
        return EXIT_FAILURE;
    }
    Results results;
    std::set<Footprint> shapes{Footprint{{0,0}}};
    const int expected_shapes[]={1,1,2,5,12,35,108,369,1285,4655};
    for (int m=1;m<=cap/6;++m) {
        if (static_cast<int>(shapes.size()) != expected_shapes[m-1])
            throw std::runtime_error("Incomplete footprint census");
        std::cout << "footprint area " << m << ": " << shapes.size() << std::endl;
        for (const auto& f: shapes) StackSearch(f,cap,results).run();
        if (m<cap/6) shapes=extend(shapes);
    }
    std::cout << "All profiles through surface 42 (squares, dominoes, volume, classes):\n";
    int inventory=0;
    for (const auto& [counts,solids]: results) {
        if (counts.first+2*counts.second>42) continue;
        std::map<int,int> volumes;
        for (const auto& s: solids) ++volumes[static_cast<int>(s.size())];
        for (auto [v,t]: volumes) {
            inventory+=t;
            std::cout << counts.first << " " << counts.second << " " << v << " " << t << '\n';
        }
    }
    std::cout << "Balanced classes through surface " << cap << ":\n";
    for (int n=2;n<=cap/3;n+=2) {
        const auto& solids=results[{n,n}];
        std::cout << "n=" << n << ": " << solids.size() << " classes\n";
        for (const auto& shape: solids) {
            std::cout << "  V=" << shape.size();
            for (auto p: shape) std::cout << ' ' << p[0] << ',' << p[1] << ',' << p[2];
            std::cout << '\n';
        }
    }
    const Solid witness{{0,0,1},{0,1,0},{0,1,2},{1,0,1},{1,1,0},
                        {1,1,1},{1,1,2},{1,2,1},{2,1,1},{3,1,1}};
    if (inventory!=12 || results[{14,14}]!=std::set<Solid>{canonical_solid(witness)})
        throw std::runtime_error("Unexpected census or witness");
    for (int n=2;n<=std::min(cap/3,18);n+=2)
        if (n!=14 && !results[{n,n}].empty()) throw std::runtime_error("Unexpected balance");
}
