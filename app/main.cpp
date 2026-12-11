#include "drain/commission.hpp"
#include "drain/receipts.hpp"

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>

namespace {

void usage(std::ostream& out) {
    out << "usage: drainage SCENARIO\n"
        << "       drainage --check SCENARIO\n"
        << "       drainage --plan SCENARIO\n"
        << "       drainage --compare BASELINE ALTERNATIVE\n"
        << "Reports are written to standard output.\n";
}

drain::Scenario read(const char* path) {
    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error(std::string("cannot open scenario ") + path);
    }
    return drain::read_scenario(input);
}

enum class Mode { run, check, plan };

int work(const char* path, Mode mode) {
    const auto scenario = read(path);
    if (mode == Mode::plan) {
        drain::write_forecast(std::cout, scenario, drain::forecast(scenario));
    } else if (mode == Mode::check) {
        std::cout << "valid," << scenario.nodes.size() << ',' << scenario.reaches.size() << ','
            << scenario.cells << ',' << scenario.phases.size() << '\n';
    } else {
        if (scenario.committed()) {
            drain::write_receipts(std::cout, scenario, drain::receipt_ranges(scenario));
        } else {
            const auto result = drain::rehearse(scenario);
            drain::write_report(std::cout, scenario, result);
        }
    }
    std::cout.flush();
    return std::cout ? 0 : 1;
}

} // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--help") {
        usage(std::cout);
        return 0;
    }
    try {
        if (argc == 2 && argv[1][0] != '-') {
            return work(argv[1], Mode::run);
        }
        if (argc == 3 && std::string(argv[1]) == "--check") {
            return work(argv[2], Mode::check);
        }
        if (argc == 3 && std::string(argv[1]) == "--plan") {
            return work(argv[2], Mode::plan);
        }
        if (argc == 4 && std::string(argv[1]) == "--compare") {
            const auto reference = read(argv[2]);
            const auto candidate = read(argv[3]);
            drain::require_comparable(reference, candidate);
            const auto a = drain::rehearse(reference);
            const auto b = drain::rehearse(candidate);
            drain::write_comparison(std::cout, reference, drain::compare(reference, a, b));
            std::cout.flush();
            return std::cout ? 0 : 1;
        }
        usage(std::cerr);
        return 2;
    } catch (const drain::ConfigError& error) {
        std::cerr << "drainage: invalid scenario: " << error.what() << '\n';
        return 2;
    } catch (const std::exception& error) {
        std::cerr << "drainage: " << error.what() << '\n';
        return 1;
    }
}
