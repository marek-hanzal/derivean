#pragma once

namespace derivean::render::world {

// All dry silicate samples on one radial section share the same pressure and melting interval.
struct SilicateMeltingInterval {
    double solidusKelvin;
    double liquidusKelvin;
};

} // namespace derivean::render::world
