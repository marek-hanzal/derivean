#pragma once

#include "volcanism/type/VolcanicFlow.hpp"

namespace derivean::volcanism {

inline constexpr int VolcanicFlowSide = 2 * VolcanicFlowHalfCells + 1;

inline bool volcanicFlowHasCell(int x, int z) {
    return std::abs(x) <= VolcanicFlowHalfCells && std::abs(z) <= VolcanicFlowHalfCells;
}

inline uint32_t volcanicFlowCell(int x, int z) {
    return uint32_t((z + VolcanicFlowHalfCells) * VolcanicFlowSide + x + VolcanicFlowHalfCells);
}

inline std::array<int, 2> volcanicFlowCoordinates(uint32_t cell) {
    return {int(cell % VolcanicFlowSide) - VolcanicFlowHalfCells, int(cell / VolcanicFlowSide) - VolcanicFlowHalfCells};
}

geometry::Vec3 volcanicFlowDirection(const geometry::TangentAnchor& anchor, uint32_t cell);
const VolcanicDepositCell& volcanicDepositCell(const VolcanicDepositRegion& region, uint32_t cell);
VolcanicDepositCell& editVolcanicDepositCell(VolcanicDepositRegion& region, uint32_t cell);
VolcanicDepositSample sampleVolcanicDeposit(const VolcanicDepositSnapshot& snapshot, geometry::Vec3 direction, double filterMeters,
                                            size_t skipRegion = size_t(-1));

// Thermal pulse from the hotter body into the original floor. Buried beneath previously laid
// volcanic products, the original floor is insulated from a later short, thin lava pass.
void conductVolcanicContact(VolcanicDepositCell& cell, double kelvin, double seconds,
                            double insulationM = 0.0, double ambientKelvin = 288.0,
                            material::Material substrate = material::Material::Soil);
double volcanicContactDepth(material::Material substrate, double seconds, double interfaceK, double ambientKelvin = 288.0);
material::Material volcanicContactAt(material::Material substrate, double depth, double seconds, double interfaceK, double ambientKelvin = 288.0);

} // namespace derivean::volcanism
