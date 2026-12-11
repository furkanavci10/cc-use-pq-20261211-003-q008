#include "drain/model.hpp"

#include <algorithm>
#include <cmath>
#include <cctype>
#include <istream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <utility>

namespace drain {
namespace {

using Words = std::vector<std::string>;
using Names = std::map<std::string, Index>;

[[noreturn]] void fail(Index line, const std::string& why) {
    throw ConfigError("line " + std::to_string(line) + ": " + why);
}

Words split(std::string line) {
    const auto comment = line.find('#');
    if (comment != std::string::npos) {
        line.erase(comment);
    }
    std::istringstream stream(line);
    Words tokens;
    std::string token;
    while (stream >> token) {
        tokens.push_back(token);
    }
    return tokens;
}

void require_size(const Words& row, Index expected, Index line) {
    if (row.size() != expected) {
        fail(line, row[0] + " has the wrong number of fields");
    }
}

void require_name(const std::string& id, Index line) {
    const auto legal = [](unsigned char c) {
        return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z')
            || (c >= '0' && c <= '9') || c == '_' || c == '-';
    };
    if (id.empty() || id.size() > 40 || !std::all_of(id.begin(), id.end(), legal)) {
        fail(line, "invalid identifier " + id);
    }
}

Index resolve(const Names& index, const std::string& id, Index line) {
    const auto found = index.find(id);
    if (found == index.end()) {
        fail(line, "unknown identifier " + id);
    }
    return found->second;
}

void insert(Names& names, const std::string& id, Index number, Index line) {
    require_name(id, line);
    if (!names.emplace(id, number).second) {
        fail(line, "duplicate identifier " + id);
    }
}

double number(const std::string& token, Index line) {
    std::istringstream parser(token);
    parser.imbue(std::locale::classic());
    double result{};
    char rest{};
    if (!(parser >> result) || (parser >> rest) || !std::isfinite(result)) {
        fail(line, "invalid finite decimal " + token);
    }
    return result;
}

Index count(const std::string& token, Index limit, Index line) {
    if (token.empty() || token.size() > 9 ||
        !std::all_of(token.begin(), token.end(), [](char c) { return c >= '0' && c <= '9'; })) {
        fail(line, "invalid integer " + token);
    }
    Index result = 0;
    for (char c : token) {
        result = result * 10 + static_cast<Index>(c - '0');
    }
    if (result > limit) {
        fail(line, "integer exceeds the supported limit");
    }
    return result;
}

Role role(const std::string& name, Index line) {
    if (name == "inlet") {
        return Role::inlet;
    }
    if (name == "junction") {
        return Role::junction;
    }
    if (name == "outlet") {
        return Role::outlet;
    }
    fail(line, "role must be inlet, junction or outlet");
}

class Reader {
public:
    Scenario read(std::istream& input) {
        std::string raw;
        while (std::getline(input, raw)) {
            ++line_;
            if (line_ > 40000 || raw.size() > 4096) {
                fail(line_, "scenario text exceeds supported bounds");
            }
            const auto row = split(std::move(raw));
            if (!row.empty()) {
                consume(row);
            }
        }
        if (!input.eof()) {
            throw ConfigError("could not read scenario");
        }
        if (!header_ || !control_ || open_) {
            throw ConfigError("scenario requires its header, run settings and closed phase blocks");
        }
        seal_network(scenario_);
        return std::move(scenario_);
    }

private:
    Scenario scenario_;
    Names nodes_;
    Names reaches_;
    Names sites_;
    Index line_{};
    bool header_{};
    bool control_{};
    bool open_{};
    bool started_phases_{};
    std::vector<bool> flows_;
    std::vector<bool> supplies_;
    std::set<Index> initialized_;

    double val(const Words& record, Index i) const {
        return number(record[i], line_);
    }

    void consume(const Words& row) {
        if (!header_) {
            if (row != Words{"drainage", "1"}) {
                fail(line_, "first line must declare drainage 1");
            }
            header_ = true;
            return;
        }
        const auto& key = row[0];
        if (open_) {
            phase_entry(key, row);
        } else if (key == "phase") {
            begin_phase(row);
        } else if (started_phases_) {
            fail(line_, "only phase blocks may follow the first phase");
        } else if (key == "run") {
            read_controls(row);
        } else if (key == "commitment") {
            read_commitment(row);
        } else if (key == "node") {
            read_node(row);
        } else if (key == "reach") {
            read_reach(row);
        } else if (key == "site") {
            read_site(row);
        } else if (key == "initial") {
            read_initial(row);
        } else {
            fail(line_, "unknown directive " + key);
        }
    }

    void read_controls(const Words& row) {
        require_size(row, 4, line_);
        if (control_) {
            fail(line_, "run settings already defined");
        }
        control_ = true;
        scenario_.sample_period = val(row, 1);
        scenario_.cfl = val(row, 2);
        scenario_.max_steps = count(row[3], 2000000, line_);
    }

    void read_commitment(const Words& row) {
        require_size(row, 3, line_);
        if (scenario_.committed()) {
            fail(line_, "shared mass commitment already defined");
        }
        scenario_.commitment_low = val(row, 1);
        scenario_.commitment_high = val(row, 2);
    }

    void read_node(const Words& row) {
        require_size(row, 3, line_);
        if (scenario_.nodes.size() == 128) {
            fail(line_, "too many nodes");
        }
        insert(nodes_, row[1], scenario_.nodes.size(), line_);
        scenario_.nodes.push_back({row[1], role(row[2], line_), {}, {}});
    }

    void read_reach(const Words& row) {
        require_size(row, 8, line_);
        if (scenario_.reaches.size() == 128) {
            fail(line_, "too many reaches");
        }
        insert(reaches_, row[1], scenario_.reaches.size(), line_);
        scenario_.reaches.push_back({
            row[1], resolve(nodes_, row[2], line_), resolve(nodes_, row[3], line_),
            count(row[4], cell_limit, line_), val(row, 5), val(row, 6), val(row, 7), 0
        });
    }

    void read_site(const Words& row) {
        require_size(row, 5, line_);
        if (scenario_.sites.size() == 128) {
            fail(line_, "too many sites");
        }
        insert(sites_, row[1], scenario_.sites.size(), line_);
        const auto reach = resolve(reaches_, row[2], line_);
        scenario_.sites.push_back({row[1], reach, val(row, 3), val(row, 4)});
    }

    void read_initial(const Words& row) {
        if (row.size() < 3) {
            fail(line_, "initial record lacks a shape");
        }
        const auto reach = resolve(reaches_, row[1], line_);
        if (!initialized_.insert(reach).second) {
            fail(line_, "initial field already declared for this reach");
        }
        if (row[2] == "uniform") {
            require_size(row, 4, line_);
            scenario_.initial.push_back({reach, Shape::uniform, val(row, 3), 0, 0});
        } else if (row[2] == "patch") {
            require_size(row, 6, line_);
            scenario_.initial.push_back({reach, Shape::patch, val(row, 3), val(row, 4), val(row, 5)});
        } else if (row[2] == "cosine") {
            require_size(row, 6, line_);
            scenario_.initial.push_back({reach, Shape::cosine, val(row, 3), val(row, 4), val(row, 5)});
        } else {
            fail(line_, "unknown initial shape " + row[2]);
        }
    }

    void begin_phase(const Words& row) {
        require_size(row, 2, line_);
        if (scenario_.phases.size() == 128) {
            fail(line_, "too many phases");
        }
        const auto reach_count = scenario_.reaches.size();
        const auto node_count = scenario_.nodes.size();
        scenario_.phases.push_back({val(row, 1), std::vector<double>(reach_count),
                                    std::vector<double>(node_count)});
        flows_.assign(reach_count, false);
        supplies_.assign(node_count, false);
        open_ = true;
        started_phases_ = true;
    }

    void phase_entry(const std::string& key, const Words& row) {
        auto& phase = scenario_.phases.back();
        if (key == "end") {
            require_size(row, 1, line_);
            if (std::find(flows_.begin(), flows_.end(), false) != flows_.end()) {
                fail(line_, "every reach needs an explicit flow in every phase");
            }
            for (Index i = 0; i < supplies_.size(); ++i) {
                if (scenario_.nodes[i].role == Role::inlet && !supplies_[i]) {
                    fail(line_, "each inlet requires an explicit supply concentration");
                }
            }
            open_ = false;
        } else if (key == "flow") {
            require_size(row, 3, line_);
            const auto reach = resolve(reaches_, row[1], line_);
            if (flows_[reach]) {
                fail(line_, "duplicate flow for " + row[1]);
            }
            flows_[reach] = true;
            phase.flow[reach] = val(row, 2);
        } else if (key == "supply") {
            require_size(row, 3, line_);
            const auto inlet = resolve(nodes_, row[1], line_);
            if (scenario_.nodes[inlet].role != Role::inlet || supplies_[inlet]) {
                fail(line_, "supply must name a unique inlet");
            }
            supplies_[inlet] = true;
            phase.source[inlet] = val(row, 2);
        } else if (key == "bound") {
            require_size(row, 4, line_);
            const auto inlet = resolve(nodes_, row[1], line_);
            if (scenario_.nodes[inlet].role != Role::inlet || supplies_[inlet]) {
                fail(line_, "bound must name a unique inlet");
            }
            supplies_[inlet] = true;
            scenario_.measurements.push_back(
                {scenario_.phases.size() - 1, inlet, val(row, 2), val(row, 3)});
        } else {
            fail(line_, "expected flow, supply, bound or end inside phase");
        }
    }
};

} // namespace

Scenario read_scenario(std::istream& source) {
    return Reader().read(source);
}

} // namespace drain
