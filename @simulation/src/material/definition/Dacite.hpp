#pragma once

#include "material/definition/Andesite.hpp"

namespace derivean::material::definition {

inline constexpr MaterialDefinition Dacite = [] {
    auto rock = Andesite;
    rock.name = "Dacite";
    rock.color = 0x9b8e89;
    rock.density = 2450.0f;
    rock.solidus = 1100.0f;
    rock.liquidus = 1320.0f;
    return rock;
}();

} // namespace derivean::material::definition
