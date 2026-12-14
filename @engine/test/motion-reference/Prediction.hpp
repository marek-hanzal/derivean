#pragma once
#include "Site.hpp"

namespace derivean::engine::test::motionReference {
struct Prediction {
    unsigned seed;
    double mixingAmplitude;
    world::MatterView initial;
    std::size_t point;
    double kilograms;
    Vector3Double pressureNewtons;
    Vector3Double gravityNewtons;
    double uncertaintyNewtons;
};
} // namespace derivean::engine::test::motionReference
