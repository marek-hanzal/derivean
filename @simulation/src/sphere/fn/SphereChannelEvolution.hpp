#pragma once

#include "sphere/type/SphereLandform.hpp"
#include "hydrology/type/RiverExchange.hpp"

#include <span>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::sim {
struct LandformDrainage;

// Width of a representative in-bank channel at the mean annual rate.
double sphereChannelWidth(double dischargeM3ps);

std::shared_ptr<SphereChannels> evolveSphereChannels(
    const planet::Planet& planet, const SphereLandform& bed, const SphereChannels* previous,
    std::span<hydrology::RiverExchange> exchange, const LandformDrainage* drainage, double years);

void limitSphereChannels(const planet::Planet& planet, const SphereLandform& bed, SphereChannels& channels);

} // namespace derivean::sim
