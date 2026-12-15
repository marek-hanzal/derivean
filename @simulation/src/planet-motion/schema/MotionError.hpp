#pragma once
#include <cstddef>
#include <optional>
#include <string>

namespace derivean::simulation::motion {
struct MotionError {
    std::string reason;
    std::optional<std::size_t> point{};
    double elapsedSeconds = 0;
    std::optional<double> retrySeconds{};
    // Outside the material law at elapsedSeconds. A shorter estimate may still be admissible.
    bool materialLimit = false;
    // A numerical or physical failure of this trial that may resolve at a shorter duration.
    bool shorterStepMayHelp = false;
    // The drift is below spatial resolution. Terminal, without a retry duration or material classification.
    bool coordinateLimit = false;
};
} // namespace derivean::simulation::motion
