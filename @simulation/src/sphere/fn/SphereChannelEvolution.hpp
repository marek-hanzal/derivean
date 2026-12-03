#pragma once

#include "sphere/type/SphereLandform.hpp"
#include "sphere/type/SphereRiverExchange.hpp"

#include <span>

namespace derivean::sim {

struct SpherePlanet;
struct LandformDrainage;

// Width of a representative in-bank channel at the mean annual rate.
double sphereChannelWidth(double dischargeM3ps);

std::shared_ptr<SphereChannels> evolveSphereChannels(
    const SpherePlanet& planet, const SphereLandform& bed, const SphereChannels* previous,
    std::span<SphereRiverExchange> exchange, const LandformDrainage* drainage, double years);

void limitSphereChannels(const SpherePlanet& planet, const SphereLandform& bed, SphereChannels& channels);

} // namespace derivean::sim
