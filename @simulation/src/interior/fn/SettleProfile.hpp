#pragma once
#include "interior/schema/MantleProfile.hpp"

namespace derivean::simulation::interior {
[[nodiscard]] bool settleProfile(MantleProfile& trial, const MantleProfile& initial, double radiusMeters,
                                 double coreMassKilograms, double surfacePressurePascals) noexcept;
}
