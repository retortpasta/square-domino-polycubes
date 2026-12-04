// Conditional enumeration: an embedded manifold boundary cannot have four
// boundary squares incident to the same grid edge (a checkerboard cross section).
// For each balanced target, enumerate a superset of the edge-regular candidates.
// The equal-area test uses domino seams, independently of the flood fills in enumerate.cpp.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Point = std::pair<int,int>;
using Shape = std::vector<Point>;
using Mask = unsigned;
using Sides = std::array<Mask,4>;
constexpr std::array<Point,4> steps{{{-1,0},{1,0},{0,-1},{0,1}}};

int size(Mask m) {
    int n = 0;
    for (; m; m &= m-1) ++n;
    return n;
}

Shape canonical(const Shape& points) {
    Shape best;
    for (int swap : {0,1}) for (int sx : {-1,1}) for (int sy : {-1,1}) {
        Shape image;
        for (auto [x,y] : points) {
            if (swap) std::swap(x,y);
            image.emplace_back(sx*x,sy*y);
        }
        int xmin = image[0].first, ymin = image[0].second;
        for (auto [x,y] : image) {
            xmin = std::min(xmin,x); ymin = std::min(ymin,y);
        }
        for (Point& p : image) { p.first -= xmin; p.second -= ymin; }
        std::sort(image.begin(),image.end());
        if (best.empty() || image<best) best=image;
    }
    return best;
}

std::set<Shape> extend(const std::set<Shape>& shapes) {
    std::set<Shape> next;
    for (const Shape& s : shapes) for (auto [x,y] : s) for (auto [dx,dy] : steps) {
        Point extra{x+dx,y+dy};
        if (std::binary_search(s.begin(),s.end(),extra)) continue;
        Shape t=s; t.push_back(extra);
        next.insert(canonical(t));
    }
    return next;
}

struct Layer {
    bool regular = true;      // No four-sheet edge perpendicular to the layer.
    bool cap_ok = true;       // Top/bottom components all have at most two squares.
    bool sides_ok = true;     // No lateral square already has two neighbors in its own layer.
    int cap_seams = 0;        // Internal edges of a patch represented by this mask.
    int lateral_seams = 0;    // Horizontal adjacencies of the lateral boundary squares.
    int perimeter = 0;
    int pop = 0;
    std::array<int,2> positive{};
    int rows = 0, columns = 0;
    Mask neighbors = 0;       // Planar edge neighborhood, within the footprint.
    Sides side{}, paired{};   // Exposed lateral squares; those paired within this layer.
};

struct Result {
    std::uint64_t footprints=0, terminals=0, matches=0;
};

class Search {
    const Shape& footprint;
    const Mask full;
    const int n, surface_limit, max_runs;
    std::vector<Layer> table;
    std::vector<Mask> allowed;
    Result& result;

    void prepare() {
        const int cells=static_cast<int>(footprint.size());
        std::vector<Sides> neighbor(cells);
        auto point_mask=[&](int x,int y) -> Mask {
            Point p{x,y};
            auto it=std::lower_bound(footprint.begin(),footprint.end(),p);
            return it==footprint.end() || *it!=p ? 0u : 1u<<(it-footprint.begin());
        };
        int width=0,height=0;
        for (int i=0;i<cells;++i) {
            auto [x,y]=footprint[i];
            width=std::max(width,x+1); height=std::max(height,y+1);
            for (int d=0;d<4;++d)
                neighbor[i][d]=point_mask(x+steps[d].first,y+steps[d].second);
        }
        // Opposite occupied quadrants with the other two empty make a four-sheet edge.
        std::vector<std::array<Mask,4>> blocks;
        for (int x=0;x+1<width;++x) for (int y=0;y+1<height;++y)
            blocks.push_back({point_mask(x,y),point_mask(x+1,y),point_mask(x,y+1),point_mask(x+1,y+1)});
        for (Mask m=1;m<=full;++m) {
            Layer& t=table[m];
            t.pop=size(m);
            Mask rows=0,cols=0;
            for (const auto& q : blocks) {
                bool a=m&q[0], b=m&q[1], c=m&q[2], d=m&q[3];
                if (a==d && b==c && a!=b) { t.regular=false; break; }
            }
            for (int i=0;i<cells;++i) {
                Mask p=1u<<i;
                if (!(m&p)) continue;
                rows |= 1u<<footprint[i].second;
                cols |= 1u<<footprint[i].first;
                int degree=0;
                for (int d=0;d<4;++d) {
                    t.neighbors |= neighbor[i][d];
                    if (m&neighbor[i][d]) ++degree;
                    else { t.side[d] |= p; ++t.perimeter; }
                }
                if (degree>=2) t.cap_ok=false;
                t.cap_seams+=degree;
            }
            t.rows=size(rows); t.columns=size(cols);
            t.positive={size(t.side[0]),size(t.side[2])};
            t.cap_seams/=2;
            for (int d=0;d<4;++d) {
                int tangent = d<2 ? 2 : 0;    // indices of the ± tangential directions
                for (int i=0;i<cells;++i) {
                    Mask p=1u<<i;
                    if (!(t.side[d]&p)) continue;
                    Mask adjacent=t.side[d] & (neighbor[i][tangent]|neighbor[i][tangent+1]);
                    if (size(adjacent)>1) t.sides_ok=false;
                    if (adjacent) t.paired[d]|=p;
                    t.lateral_seams+=size(adjacent);
                }
            }
            t.lateral_seams/=2;
            if (t.sides_ok && t.regular) allowed.push_back(m);
        }
    }

    void visit(Mask prev, Mask used, int surface, int runs, int rx, int ry, int seams,
               const Sides& paired) {
        if (surface==surface_limit) {
            if (used==full && table[prev].cap_ok) {
                ++result.terminals;
                if (seams+table[prev].cap_seams==n) ++result.matches;
            }
            return;
        }
        if (surface+4>surface_limit) return;
        for (Mask m : allowed) {
            if (prev && !(m&prev)) continue;
            Mask enter=m&~prev, leave=prev&~m;
            if (!table[enter].cap_ok || !table[leave].cap_ok) continue;
            if (enter & table[leave].neighbors) continue; // Four-sheet horizontal edge.
            Mask occupied=used|m;
            Mask unseen=full&~occupied;
            int missing=table[unseen].pop;
            int new_runs=runs+table[enter].pop;
            if (new_runs+missing>max_runs) continue;
            const Layer& t=table[m];
            int new_surface=surface+t.perimeter+2*table[enter].pop;
            if (new_surface+2*missing+(missing ? 4 : 0)>surface_limit) continue;
            int min_runs=new_runs+missing;
            int new_rx=rx+t.positive[0], new_ry=ry+t.positive[1];
            // Choose the axis with the fewest runs. In the other directions,
            // every previously unseen row or column still needed costs a run
            // in some as-yet-unplaced layer.
            if (min_runs+std::max(min_runs,new_rx+table[unseen].rows)+
                         std::max(min_runs,new_ry+table[unseen].columns)>surface_limit/2)
                continue;
            int new_seams=seams+table[enter].cap_seams+table[leave].cap_seams+t.lateral_seams;
            Sides new_paired{};
            bool valid=true;
            for (int d=0;d<4;++d) {
                Mask common=table[prev].side[d]&t.side[d];
                // A patch of size at most two has no square with two edge-neighbors.
                if (common&(paired[d]|t.paired[d])) { valid=false; break; }
                new_paired[d]=common|t.paired[d];
                new_seams+=size(common);
            }
            if (valid && new_seams<=n)
                visit(m,occupied,new_surface,new_runs,new_rx,new_ry,new_seams,new_paired);
        }
    }
public:
    Search(const Shape& s, int monominoes, int dominoes, Result& total)
        : footprint(s), full((1u<<s.size())-1), n(dominoes), surface_limit(monominoes+2*dominoes),
          max_runs(surface_limit/6), table(full+1), result(total) { prepare(); }
    void run() { ++result.footprints; visit(0,0,0,0,0,0,0,{}); }
};

Result enumerate(int n) {
    std::set<Shape> shapes{Shape{{0,0}}};
    Result total;
    int cap=n/2;
    constexpr std::array<int,10> expected_free{1,1,2,5,12,35,108,369,1285,4655};
    for (int k=1; k<=cap; ++k) {
        if (shapes.size()!=static_cast<unsigned>(expected_free[k-1]))
            throw std::logic_error("Incorrect planar footprint count.");
        for (const Shape& s : shapes) Search(s,n,n,total).run();
        if (k<cap) shapes=extend(shapes);
    }
    return total;
}

int main(int argc, char** argv) {
    const int first = argc==2 ? std::stoi(argv[1]) : 14;
    const int last  = argc==2 ? first : 20;
    if (argc>2 || first<2 || first>20 || first%2) {
        std::cerr<<"Usage: regular [even multiplicity in 2..20]\n";
        return 2;
    }
    // In a single occupied column the unit cube gives six monomino faces;
    // a two-cube column gives two monomino faces and four domino faces.
    Shape column{{0,0}};
    Result cube, elongated;
    Search(column,6,0,cube).run();
    Search(column,2,4,elongated).run();
    if (cube.matches!=1 || elongated.matches!=1)
        throw std::logic_error("The box controls failed.");
    for(int n=first;n<=last;n+=2) {
        Result out=enumerate(n);
        std::cout<<"n="<<n<<": "<<out.footprints<<" footprints, "<<out.terminals
                 <<" terminal stacks surviving restrictions, "<<out.matches<<" balanced.\n";
        if (n>=14 && n<=20 && out.matches) throw std::logic_error("Unexpected balanced stack.");
    }
}
