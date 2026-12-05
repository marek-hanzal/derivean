#pragma once

#include "geometry/type/Vec3.hpp"
#include "grid/type/IcoGrid.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "isostasy/type/TopographyState.hpp"
#include "material/type/MaterialDefinition.hpp"
#include "ocean/type/OceanState.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/type/CrustState.hpp"
#include "volcanism/type/VolcanicFlow.hpp"
#include "volcanism/type/VolcanicState.hpp"

#include <memory>
#include <span>

namespace derivean::weather {
struct SpectralAir;
} // namespace derivean::weather

namespace derivean::volcanism {

struct VolcanicSurfaceSample {
    double ground{};
    double water{};
    double temperatureK{288.0};
    double preVolcanicCoverM{};
    double coverM{};
    material::Material surface{material::Material::Basalt};
    material::Material preVolcanicSurface{material::Material::Basalt};
    VolcanicDepositSample deposit;
};

struct SurfaceSampler {
    VolcanicSurfaceSample (*sample)(const void* user, geometry::Vec3 unitDir, double footprintM){};
    const void* user{};

    VolcanicSurfaceSample operator()(geometry::Vec3 unitDir, double footprintM = 0.0) const {
        return sample ? sample(user, unitDir, footprintM) : VolcanicSurfaceSample{};
    }
};

struct VolcanicSiteInput {
    const grid::IcoGrid* grid{};
    const rheology::LidState& lid;
    const tectonics::CrustState& crust;
    const isostasy::TopographyState& topography;
    const ocean::OceanState& ocean;
    const hydrology::HydrologyState& hydrology;
    const VolcanicState& volcanism;
    std::span<const float> mantleTemp;
    double mantlePotentialKelvin{};
    double lithosphereM{};
    double primitiveSilicaMassFraction{0.45};
    bool nucleated{};
};

struct VolcanicVentContext {
    VolcanicSiteInput siteInput;
    VolcanicState& volcanism;
    SurfaceSampler surface;
};

struct VolcanicAshContext {
    double weatherDatumM{};
    const VolcanicDepositSnapshot* volcanicDeposits{};
    SurfaceSampler surface;
    const VolcanicFlowState* flowState{};
};

struct VolcanicFlowContext {
    const grid::IcoGrid* grid{};
    tectonics::CrustState& crust;
    double& magmaticWater;
    double& interiorFelsic;
    double& interiorBasalt;
    double& liveVolcanicFelsic;
    double& liveVolcanicBasalt;
    double weatherDatumM{};
    std::shared_ptr<const VolcanicDepositSnapshot>& volcanicDeposits;
    SurfaceSampler surface;
    double* co2Bar{};
    double* outgassedCarbonMol{};
    uint64_t geologyRevision{};
    std::span<const weather::SpectralAir* const> weatherBatch{};
};

} // namespace derivean::volcanism
