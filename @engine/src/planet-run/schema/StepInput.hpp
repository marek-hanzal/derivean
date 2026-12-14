#pragma once
#include <boost/multiprecision/cpp_int.hpp>
#include <concepts>

namespace derivean::engine::planetRun {
// Preserve the caller's sign and full magnitude through the application and S03 range checks.
struct StepInput {
    template <std::integral Integer>
        requires(!std::same_as<Integer, bool>)
    StepInput(Integer input) : value(input) {
    }

    boost::multiprecision::cpp_int value;
};
} // namespace derivean::engine::planetRun
