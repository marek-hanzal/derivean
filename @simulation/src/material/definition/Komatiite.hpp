#pragma once

#include "material/definition/Peridotite.hpp"

namespace derivean::material::definition {

inline constexpr MaterialDefinition Komatiite = [] {
    auto rock = Peridotite;
    rock.name = "Komatiite";
    rock.color = 0x526157;
    rock.density = 3100.0f;
    rock.solidus = 1450.0f;
    rock.liquidus = 1840.0f;
    return rock;
}();

} // namespace derivean::material::definition
