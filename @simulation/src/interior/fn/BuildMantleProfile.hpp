#pragma once

#include "interior/schema/MantleProfile.hpp"

#include <cstdint>
#include <optional>

namespace derivean::simulation::interior {

[[nodiscard]] std::optional<MantleProfile> buildMantleProfile(double surfaceRadiusMeters, double coreRadiusMeters,
                                                              double coreMassKilograms, double mantleMassKilograms,
                                                              double surfacePressurePascals,
                                                              double potentialTemperature,
                                                              std::uint32_t referenceColumnCount);

} // namespace derivean::simulation::interior
