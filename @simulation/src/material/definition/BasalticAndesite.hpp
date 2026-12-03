#pragma once

#include "material/definition/Andesite.hpp"

namespace derivean::material::definition {

inline constexpr MaterialDefinition BasalticAndesite = [] {
    auto rock = Andesite;
    rock.name = "Basaltic andesite";
    rock.color = 0x68696a;
    rock.density = 2750.0f;
    rock.solidus = 1220.0f;
    rock.liquidus = 1450.0f;
    return rock;
}();

} // namespace derivean::material::definition
