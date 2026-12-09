#pragma once

#include <string>

namespace derivean::application {

struct PlanetEventMapAction {
    enum class Kind { Focus, Visit };
    Kind kind;
    std::string identifier;
};

} // namespace derivean::application
