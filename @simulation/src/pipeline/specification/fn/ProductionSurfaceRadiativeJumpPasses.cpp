#include "pipeline/fn/CompileProductionSimulationPlan.hpp"


#include <array>

namespace derivean::simulation::pipeline {

namespace {

constexpr std::uint8_t kSurfaceRadiativeJumpGroup = 4U;
constexpr std::uint8_t kSurfaceAnchorInteriorGroup = 5U;

constexpr std::array<SimulationPassSpecification, 6> kProductionSurfaceRadiativeJumpPasses = {{
    {
        "surface_radiative_cooling",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget |
            SimulationFieldMask::MaterialPhase,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        {},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceRadiativeCooling,
        kSurfaceRadiativeJumpGroup,
    },
    {
        "surface_solar_insolation",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        {},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceSolarInsolation,
        kSurfaceRadiativeJumpGroup,
    },
    {
        "surface_interior_geothermal",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::MantleThermalReservoir | SimulationFieldMask::CrustThickness,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        {"surface_radiative_cooling", "surface_solar_insolation"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceInteriorGeothermal,
        kSurfaceRadiativeJumpGroup,
    },
    {
        "surface_radiative_thermodynamic_equilibration",
        SimulationPassKind::Equilibration,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        {"surface_interior_geothermal"},
        SimulationFieldMask::None,
        SimulationFieldMask::TotalEnthalpy,
        SimulationPassIdentifier::SurfaceRadiativeThermodynamicEquilibration,
        kSurfaceRadiativeJumpGroup,
    },
    {
        "surface_anchor_interior_step",
        SimulationPassKind::Process,
        SimulationFieldMask::AnchorInteriorEnthalpy | SimulationFieldMask::MantleThermalReservoir |
            SimulationFieldMask::CrustThickness,
        SimulationFieldMask::AnchorInteriorEnthalpy | SimulationFieldMask::MantleThermalReservoir |
            SimulationFieldMask::CrustThickness,
        {"surface_radiative_thermodynamic_equilibration"},
        SimulationFieldMask::AnchorInteriorEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceAnchorInteriorStep,
        kSurfaceAnchorInteriorGroup,
    },
    {
        "surface_anchor_interior_equilibration",
        SimulationPassKind::Equilibration,
        SimulationFieldMask::AnchorInteriorEnthalpy,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        {"surface_anchor_interior_step"},
        SimulationFieldMask::None,
        SimulationFieldMask::AnchorInteriorEnthalpy,
        SimulationPassIdentifier::SurfaceAnchorInteriorEquilibration,
        kSurfaceAnchorInteriorGroup,
    },
}};

} // namespace

std::span<const SimulationPassSpecification> productionSurfaceRadiativeJumpPassSpecifications() noexcept {
    return kProductionSurfaceRadiativeJumpPasses;
}

} // namespace derivean::simulation::pipeline
