#pragma once
#include <cstdint>

namespace derivean::application::input {
struct FlightInput {
    bool forward = false;
    bool backward = false;
    bool left = false;
    bool right = false;
    bool rise = false;
    bool leftControl = false;
    bool rightControl = false;
    std::uint64_t lastNanoseconds = 0;
};
} // namespace derivean::application::input
