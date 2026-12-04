// A layer-by-layer census of polycubes whose boundary faces are monominoes or dominoes.
// Build: c++ -std=c++17 -O2 -Wall -Wextra -pedantic enumerate.cpp -o enumerate
// Run: ./enumerate          or: ./enumerate --json > data/balanced.json
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using Mask = std::uint64_t;
using Point = std::array<int, 3>;
using Shape = std::vector<Point>;
using Histogram = std::array<int, 3>;
using Sides = std::array<Mask, 4>;
constexpr int max_surface = 42;

int population(Mask mask) { return __builtin_popcountll(mask); }

struct Orbit {
    Shape representative;
    int proper_images;
    int all_images;
};

Orbit symmetry_orbit(const Shape& points) {
    std::set<Shape> rotations, all;
    Point permutation{0, 1, 2};
    do {
        int inversions = 0;
        for (int i = 0; i < 3; ++i)
            for (int j = i + 1; j < 3; ++j)
                inversions += permutation[i] > permutation[j];
        for (int flips = 0; flips < 8; ++flips) {
            Shape image;
            Point offset{};
            for (Point point : points) {
                Point moved{};
                for (int i = 0; i < 3; ++i) {
                    moved[i] = point[permutation[i]] * ((flips & (1 << i)) ? -1 : 1);
                    if (image.empty() || moved[i] < offset[i]) offset[i] = moved[i];
                }
                image.push_back(moved);
            }
            for (Point& point : image)
                for (int i = 0; i < 3; ++i) point[i] -= offset[i];
            std::sort(image.begin(), image.end());
            all.insert(image);
            if ((inversions + population(flips)) % 2 == 0) rotations.insert(image);
        }
    } while (std::next_permutation(permutation.begin(), permutation.end()));
    return {*all.begin(), int(rotations.size()), int(all.size())};
}

struct Record {
    Histogram faces;
    int proper_images;
    int all_images;
};

struct Census {
    std::map<Shape, Record> classes;
    std::map<std::pair<int,int>, std::uint64_t> census;
    std::uint64_t boxes = 0, footprints = 0;

    void record(const Histogram& faces, const Shape& shape) {
        ++census[{faces[1], faces[2]}];  // Before quotienting by all spatial symmetries.
        Orbit orbit = symmetry_orbit(shape);
        classes.emplace(orbit.representative, Record{faces, orbit.proper_images, orbit.all_images});
    }
};

class Box {
    const int a, b, c, plane;
    const std::array<int,3> step;
    std::array<std::array<Mask,2>,3> wall{};
    std::vector<Sides> exposed;
    std::vector<int> perimeter;
    std::vector<bool> small;
    std::vector<Mask> layers;
    Mask footprint = 0;
    Census& census;

    Mask shift(Mask mask, int axis, int positive) const {
        mask &= ~wall[axis][positive];
        return positive ? mask << step[axis] : mask >> step[axis];
    }
    Mask component(Mask mask, int ignore) const {
        Mask current = mask & -mask;
        for (;;) {
            Mask neighbors = 0;
            for (int axis = 0; axis < 3; ++axis)
                if (axis != ignore)
                    neighbors |= shift(current, axis, 0) | shift(current, axis, 1);
            Mask expanded = current | (neighbors & mask);
            if (current == expanded) return current;
            current = expanded;
        }
    }
    bool add_faces(Mask mask, int ignore, Histogram& counts) const {
        while (mask) {
            Mask part = component(mask, ignore);
            int area = population(part);
            if (area > 2) return false;
            ++counts[area];
            mask ^= part;
        }
        return true;
    }
    bool representative(Mask original) const {
        for (int flip_x : {0, 1}) for (int flip_y : {0, 1}) {
            for (int transpose = 0; transpose <= (a == b); ++transpose) {
                Mask reflected = 0;
                for (int i = 0; i < plane; ++i) {
                    if (!(original & (Mask{1} << i))) continue;
                    int x = i % a, y = i / a;
                    if (flip_x) x = a-1-x;
                    if (flip_y) y = b-1-y;
                    if (transpose) std::swap(x,y);
                    reflected |= Mask{1} << (a*y+x);
                }
                if (reflected < original) return false;
            }
        }
        return true;
    }
    void inspect(Mask solid, Mask cap, const Sides& sides, Histogram faces, int surface) {
        if (component(solid, -1) != solid || !add_faces(cap, 2, faces)) return;
        for (int d = 0; d < 4; ++d) {
            if (!add_faces(sides[d], d/2, faces)) return;
        }
        if (faces[1] + 2*faces[2] != surface) throw std::logic_error("Surface mismatch.");
        Shape shape;
        for (int i = 0; i < plane*c; ++i)
            if (solid & (Mask{1} << i)) shape.push_back({i%a, i/a%b, i/plane});
        census.record(faces, shape);
    }
    void visit(int z, Mask previous, Mask used, Mask solid, int surface,
               const Sides& sides, const Histogram& horizontal) {
        if (z == c) {
            if (used == footprint) inspect(solid, previous, sides, horizontal, surface);
            return;
        }
        int remaining = c-z-1;
        for (Mask next : layers) {
            if (z && !(previous & next)) continue;
            Mask entered = next & ~previous, left = previous & ~next;
            if (!small[entered] || !small[left]) continue;
            int new_surface = surface + perimeter[next] + 2*population(entered);
            Mask missing = footprint & ~(used | next);
            if (new_surface + 4*remaining + 2*population(missing) > max_surface) continue;
            if (remaining == 0 && (missing || !small[next])) continue;
            Sides new_sides{};
            bool admissible = true;
            for (int d = 0; d < 4; ++d) {
                new_sides[d] = sides[d] | (exposed[next][d] << (z*plane));
                Histogram scratch{};
                if (!add_faces(new_sides[d], d/2, scratch)) {
                    admissible = false; // Later layers can only enlarge existing lateral patches.
                    break;
                }
            }
            if (!admissible) continue;
            Histogram new_horizontal = horizontal;
            add_faces(entered, 2, new_horizontal);
            add_faces(left, 2, new_horizontal);
            visit(z+1, next, used|next, solid|(next << (z*plane)),
                  new_surface, new_sides, new_horizontal);
        }
    }
public:
    Box(int x, int y, int z, Census& counts)
        : a(x), b(y), c(z), plane(x*y), step{1,x,x*y}, census(counts) {
        if (plane*c > 64) throw std::logic_error("Bitmask capacity exceeded.");
        for (int i = 0; i < plane*c; ++i) {
            Point position{i%a, i/a%b, i/plane}, extent{a,b,c};
            for (int d = 0; d < 3; ++d) {
                if (position[d] == 0) wall[d][0] |= Mask{1} << i;
                if (position[d] == extent[d]-1) wall[d][1] |= Mask{1} << i;
            }
        }
        int end = 1 << plane;
        exposed.resize(end);
        perimeter.resize(end);
        small.resize(end);
        for (int m = 0; m < end; ++m) {
            Histogram scratch{};
            small[m] = add_faces(m, 2, scratch);
            for (int d = 0; d < 4; ++d) {
                exposed[m][d] = m & ~shift(m,d/2,d%2);
                perimeter[m] += population(exposed[m][d]);
            }
        }
    }
    void run() {
        ++census.boxes;
        // Sum of the three orthogonal projection areas is at most half the surface.
        // A connected projection of spans u,v has at least u+v-1 cells.
        const int limit = max_surface/2 - (a+c-1) - (b+c-1);
        for (Mask f = 1; f < (Mask{1} << plane); ++f) {
            if (population(f) > limit || component(f,2) != f) continue;
            if (!(f & wall[0][0]) || !(f & wall[0][1]) ||
                !(f & wall[1][0]) || !(f & wall[1][1])) continue;
            if (!representative(f)) continue;
            ++census.footprints;
            footprint = f;
            layers.clear();
            for (Mask m = f; m; m = (m-1) & f) layers.push_back(m);
            visit(0, 0, 0, 0, 0, {}, {});
        }
    }
};

void write_json(const Census& counts) {
    std::cout << "{\n  \"surface_limit\": 42,\n  \"symmetries\": \"signed coordinate permutations and translations\",\n  \"shapes\": [\n";
    bool first_shape = true;
    for (const auto& [shape, record] : counts.classes) {
        if (record.faces[1] != record.faces[2]) continue;
        if (!first_shape) std::cout << ",\n";
        first_shape = false;
        std::cout << "    {\"volume\": " << shape.size() << ", \"multiplicity\": " << record.faces[1]
                  << ", \"proper_images\": " << record.proper_images
                  << ", \"all_images\": " << record.all_images << ", \"cells\": [";
        for (std::size_t i = 0; i < shape.size(); ++i) {
            if (i) std::cout << ", ";
            std::cout << "[" << shape[i][0] << ", " << shape[i][1] << ", " << shape[i][2] << "]";
        }
        std::cout << "]}";
    }
    std::cout << "\n  ]\n}\n";
}

int main(int argc, char** argv) {
    if (argc > 2 || (argc == 2 && std::string(argv[1]) != "--json")) {
        std::cerr << "Usage: enumerate [--json]\n";
        return 2;
    }
    Census counts;
    // 2(a+b+c)-3 <= Pxy+Pyz+Pxz <= 21.
    for (int a = 1; 3*a <= 12; ++a)
        for (int b = a; a+2*b <= 12; ++b)
            for (int c = b; a+b+c <= 12; ++c)
                Box(a,b,c,counts).run();
    if (argc == 2) { write_json(counts); return 0; }
    std::uint64_t accepted = 0;
    for (const auto& item : counts.census) accepted += item.second;
    std::cout << counts.boxes << " boxes; " << counts.footprints << " footprints; "
              << accepted << " connected layer stacks with all face areas at most two.\n";
    std::map<std::array<int,3>, int> free, rotations;
    for (const auto& [shape, rec] : counts.classes) {
        std::array<int,3> key{rec.faces[1], rec.faces[2], int(shape.size())};
        ++free[key];
        rotations[key] += rec.all_images / rec.proper_images;
    }
    std::cout << "All " << counts.classes.size() << " congruence classes, by face counts and volume:\n"
              << "singletons dominoes volume full-classes rotation-classes\n";
    for (const auto& [key, n] : free) {
        std::cout << key[0] << " " << key[1] << " " << key[2] << " " << n << " "
                  << rotations[key] << "\n";
    }
}
