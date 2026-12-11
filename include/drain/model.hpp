#pragma once
#include <cstddef>
#include <iosfwd>
#include <stdexcept>
#include <string>
#include <vector>

namespace drain {

using Index = std::size_t;

enum class Role { inlet, junction, outlet };
enum class Shape { uniform, patch, cosine };

struct Node {
    std::string id;
    Role role;
    std::vector<Index> incoming;
    std::vector<Index> outgoing;
};

struct Reach {
    std::string id;
    Index from{};
    Index to{};
    Index cells{};
    double length{};
    double area{};
    double dispersion{};
    Index offset{};
    double width() const { return length / static_cast<double>(cells); }
    double volume() const { return area * width(); }
};

struct Initial {
    Index reach;
    Shape shape;
    double first;
    double second;
    double third;
};

struct Phase {
    double end;
    std::vector<double> flow;
    std::vector<double> source;
};

struct Site {
    std::string id;
    Index reach;
    double position;
    double threshold;
};

// One bounded inlet measurement: the supply concentration of `inlet` during
// `phase` is only known to lie inside [low, high].
struct Measurement {
    Index phase;
    Index inlet;
    double low;
    double high;
};

struct Scenario {
    std::vector<Node> nodes;
    std::vector<Reach> reaches;
    std::vector<Phase> phases;
    std::vector<Initial> initial;
    std::vector<Site> sites;
    std::vector<Measurement> measurements;
    Index cells{};
    double sample_period{};
    double cfl{};
    Index max_steps{};
    // Shared commitment on the total injected mass over the whole rehearsal.
    // Negative means no commitment was declared.
    double commitment_low{-1};
    double commitment_high{-1};
    bool committed() const { return commitment_low >= 0; }
};

constexpr Index cell_limit = 240000;
constexpr Index sample_row_limit = 120000;

Scenario read_scenario(std::istream& source);
void seal_network(Scenario& scenario);
std::vector<double> initial_field(const Scenario& scenario);
const char* role_name(Role role);

class ConfigError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

} // namespace drain
