#pragma once
#include "drain/commission.hpp"

#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace check {

inline void truth(bool actual, const std::string& message) {
    if (!actual) {
        throw std::runtime_error(message);
    }
}

inline void close(double actual, double expected, double tolerance, const std::string& message) {
    if (!std::isfinite(actual) || std::abs(actual - expected) > tolerance) {
        std::ostringstream error;
        error.precision(17);
        error << message << ": expected " << expected << ", got " << actual;
        throw std::runtime_error(error.str());
    }
}

template <class Exception, class Test>
void raises(Test test, const std::string& contains) {
    try {
        test();
    } catch (const Exception& error) {
        truth(std::string(error.what()).find(contains) != std::string::npos, error.what());
        return;
    }
    throw std::runtime_error("expected an error containing " + contains);
}

inline drain::Scenario parse(const std::string& input) {
    std::istringstream stream(input);
    return drain::read_scenario(stream);
}

inline std::string report(const drain::Scenario& s, const drain::Result& r) {
    std::ostringstream stream;
    drain::write_report(stream, s, r);
    return stream.str();
}

template <class Test>
int main_of(Test test) {
    try {
        test();
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

} // namespace check
