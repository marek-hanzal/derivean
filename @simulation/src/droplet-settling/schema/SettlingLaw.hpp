#pragma once

namespace derivean::simulation::dropletSettling {

struct SettlingLaw {
    double inwardTerminalSpeedMetersPerSecond;
    double hindranceExponent;
};

} // namespace derivean::simulation::dropletSettling
