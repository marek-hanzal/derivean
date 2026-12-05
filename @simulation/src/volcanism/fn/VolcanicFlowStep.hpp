#pragma once

#include "volcanism/fn/VolcanicDeposit.hpp"

#include <functional>

namespace derivean::volcanism {

inline constexpr double VolcanicCellArea = VolcanicFlowCellM * VolcanicFlowCellM;

struct VolcanicFlowEdits {
    int minX{VolcanicFlowHalfCells + 1}, minZ{VolcanicFlowHalfCells + 1};
    int maxX{-VolcanicFlowHalfCells - 1}, maxZ{-VolcanicFlowHalfCells - 1};
    double timeSeconds{};

    void touch(uint32_t cell);
    bool empty() const { return minX > maxX; }
    VolcanicFlowPatch patch(const geometry::TangentAnchor& anchor) const;
};

struct VolcanicFlowBalance {
    double settledM3{}, boundaryM3{};
    VolcanicCoolingOutput cooling;
};

using VolcanicGroundSampler = std::function<VolcanicFlowGround(uint32_t)>;
using VolcanicExternalHeight = std::function<double(uint32_t)>;

VolcanicFlowGround volcanicFlowGroundAt(VolcanicFlowRegion& region, uint32_t cell, const VolcanicGroundSampler& sampler);
double volcanicMobileHeight(VolcanicFlowKind kind, double denseM3);
double volcanicHydraulicDepth(VolcanicFlowKind kind, double denseM3);
void mixVolcanicMobile(VolcanicMobile& into, const VolcanicMobile& material, double volume, bool solidCrust = false);
VolcanicFlowBalance stepVolcanicMedium(VolcanicFlowRegion& region, VolcanicDepositRegion& deposits,
                                       VolcanicFlowKind kind, double dt, const VolcanicGroundSampler& sampleGround,
                                       VolcanicFlowEdits& edits, const VolcanicExternalHeight& externalGround = {});
VolcanicCoolingOutput coolVolcanicLava(VolcanicFlowRegion& region, VolcanicDepositRegion& deposits, double dt,
                                       VolcanicFlowEdits& edits, const VolcanicExternalHeight& externalGround = {},
                                       const VolcanicGroundSampler& sampleGround = {});

double volcanicLavaSolidus(double silicaMassFraction);
material::Material volcanicLavaMaterial(double silicaMassFraction, bool quenched);
VolcanicCoolingOutput coolVolcanicBody(VolcanicMobile& body, VolcanicFlowRegion& region, VolcanicDepositRegion& deposits,
                                       VolcanicFlowEdits& edits, uint32_t cell, double thickness, double waterDepthM,
                                       double substrateTopM, double dt);
void heatVolcanicFloor(VolcanicDepositRegion& deposits, VolcanicFlowEdits& edits, uint32_t cell,
                       double kelvin, double dt, double substrateTopM, double ambientKelvin = 288.0,
                       material::Material substrate = material::Material::Soil);

} // namespace derivean::volcanism
