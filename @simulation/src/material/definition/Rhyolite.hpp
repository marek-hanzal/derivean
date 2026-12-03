#pragma once

#include "material/definition/Dacite.hpp"

namespace derivean::material::definition {

inline constexpr MaterialDefinition Rhyolite = [] {
    auto rock = Dacite;
    rock.name = "Rhyolite";
    rock.color = 0xb1a096;
    rock.density = 2350.0f;
    rock.solidus = 1020.0f;
    rock.liquidus = 1250.0f;
    return rock;
}();

} // namespace derivean::material::definition
