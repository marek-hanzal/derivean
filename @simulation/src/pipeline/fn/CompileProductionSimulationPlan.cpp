// Cohesive production pass specifications and toggle-driven DAG compilation shared by @simulation and @render GPU dispatch (825 lines).
#include "pipeline/fn/CompileProductionSimulationPlan.hpp"

#include "interior/fn/InteriorProperties.hpp"
#include "pipeline/fn/CompileSimulationGraph.hpp"

#include <algorithm>
#include <array>
#include <vector>

namespace derivean::simulation::pipeline {

namespace {

constexpr std::uint8_t kPlanetEdgeFluxGroup = 1U;
constexpr std::uint8_t kPlanetMantleDiffusionGroup = 2U;
constexpr std::uint8_t kPlanetCellUpdateGroup = 3U;

constexpr std::uint8_t kPlanetJumpMantleDiffusionGroup = 1U;
constexpr std::uint8_t kPlanetRadiativeJumpGroup = 2U;

constexpr std::uint8_t kSurfaceContinuumStepGroup = 1U;
constexpr std::uint8_t kSurfaceTwoWayCouplingGroup = 2U;
constexpr std::uint8_t kSurfaceCouplingRefluxGroup = 3U;
constexpr std::uint8_t kSurfaceRadiativeJumpGroup = 4U;
constexpr std::uint8_t kSurfaceAnchorInteriorGroup = 5U;

constexpr std::array<SimulationPassSpecification, 11> kProductionPlanetStepPasses = {{
    {
        "planet_edge_flux",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::SolidFraction | SimulationFieldMask::BedrockElevation,
        SimulationFieldMask::None,
        {},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetEdgeFlux,
        kPlanetEdgeFluxGroup,
    },
    {
        "planet_mantle_lateral_diffusion",
        SimulationPassKind::Process,
        SimulationFieldMask::MantleThermalReservoir,
        SimulationFieldMask::MantleThermalReservoir,
        {"planet_edge_flux"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetMantleLateralDiffusion,
        kPlanetMantleDiffusionGroup,
    },
    {
        "planet_continuum_advection",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy,
        {"planet_edge_flux"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetContinuumAdvection,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_radiative_cooling",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        {"planet_continuum_advection"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRadiativeCooling,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_solar_insolation",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        {"planet_continuum_advection"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetSolarInsolation,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_radiogenic_heating",
        SimulationPassKind::Process,
        SimulationFieldMask::MantleThermalReservoir,
        SimulationFieldMask::MantleThermalReservoir,
        {"planet_mantle_lateral_diffusion"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRadiogenicHeating,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_interior_geothermal",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::MantleThermalReservoir | SimulationFieldMask::CrustThickness,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::MantleThermalReservoir |
            SimulationFieldMask::CrustThickness,
        {"planet_radiative_cooling", "planet_solar_insolation", "planet_radiogenic_heating"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetInteriorGeothermal,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_thermodynamic_equilibration",
        SimulationPassKind::Equilibration,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        {"planet_interior_geothermal"},
        SimulationFieldMask::None,
        SimulationFieldMask::TotalEnthalpy,
        SimulationPassIdentifier::PlanetThermodynamicEquilibration,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_coriolis_rotation",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::SolidFraction,
        SimulationFieldMask::Momentum,
        {"planet_thermodynamic_equilibration"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetCoriolisRotation,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_rheology_drag",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::Temperature |
            SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        SimulationFieldMask::Momentum,
        {"planet_coriolis_rotation"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRheologyDrag,
        kPlanetCellUpdateGroup,
    },
    {
        "planet_crustal_differentiation_and_isostasy",
        SimulationPassKind::Process,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase |
            SimulationFieldMask::MantleThermalReservoir | SimulationFieldMask::CrustThickness |
            SimulationFieldMask::BedrockElevation,
        SimulationFieldMask::BedrockElevation | SimulationFieldMask::MaterialPhase |
            SimulationFieldMask::MantleThermalReservoir | SimulationFieldMask::CrustThickness,
        {"planet_rheology_drag"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetCrustalDifferentiationAndIsostasy,
        kPlanetCellUpdateGroup,
    },
}};

constexpr std::array<SimulationPassSpecification, 7> kProductionPlanetRadiativeJumpPasses = {{
    {
        "planet_radiative_jump_mantle_lateral_diffusion",
        SimulationPassKind::Process,
        SimulationFieldMask::MantleThermalReservoir,
        SimulationFieldMask::MantleThermalReservoir,
        {},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRadiativeJumpMantleLateralDiffusion,
        kPlanetJumpMantleDiffusionGroup,
    },
    {
        "radiative_cooling_jump",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget | SimulationFieldMask::SimulationClock,
        {},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRadiativeCoolingJump,
        kPlanetRadiativeJumpGroup,
    },
    {
        "solar_insolation_jump",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        {},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetSolarInsolationJump,
        kPlanetRadiativeJumpGroup,
    },
    {
        "planet_radiative_jump_radiogenic_heating",
        SimulationPassKind::Process,
        SimulationFieldMask::MantleThermalReservoir,
        SimulationFieldMask::MantleThermalReservoir,
        {"planet_radiative_jump_mantle_lateral_diffusion"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRadiativeJumpRadiogenicHeating,
        kPlanetRadiativeJumpGroup,
    },
    {
        "planet_interior_geothermal",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::MantleThermalReservoir | SimulationFieldMask::CrustThickness,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::MantleThermalReservoir |
            SimulationFieldMask::CrustThickness,
        {"radiative_cooling_jump", "solar_insolation_jump", "planet_radiative_jump_radiogenic_heating"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetInteriorGeothermalJump,
        kPlanetRadiativeJumpGroup,
    },
    {
        "thermodynamic_phase_equilibration",
        SimulationPassKind::Equilibration,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        {"planet_interior_geothermal"},
        SimulationFieldMask::None,
        SimulationFieldMask::TotalEnthalpy,
        SimulationPassIdentifier::PlanetRadiativeJumpThermodynamicEquilibration,
        kPlanetRadiativeJumpGroup,
    },
    {
        "planet_radiative_jump_differentiation_and_isostasy",
        SimulationPassKind::Process,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase |
            SimulationFieldMask::MantleThermalReservoir | SimulationFieldMask::CrustThickness |
            SimulationFieldMask::BedrockElevation,
        SimulationFieldMask::BedrockElevation | SimulationFieldMask::MaterialPhase |
            SimulationFieldMask::MantleThermalReservoir | SimulationFieldMask::CrustThickness,
        {"thermodynamic_phase_equilibration"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::PlanetRadiativeJumpDifferentiationAndIsostasy,
        kPlanetRadiativeJumpGroup,
    },
}};

constexpr std::array<SimulationPassSpecification, 14> kProductionSurfaceStepPasses = {{
    {
        "surface_continuum_step",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::SolidFraction | SimulationFieldMask::BedrockElevation,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy,
        {},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceContinuumStep,
        kSurfaceContinuumStepGroup,
    },
    {
        "surface_thermodynamic_equilibration",
        SimulationPassKind::Equilibration,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        {"surface_continuum_step"},
        SimulationFieldMask::None,
        SimulationFieldMask::TotalEnthalpy,
        SimulationPassIdentifier::SurfaceThermodynamicEquilibration,
        kSurfaceContinuumStepGroup,
    },
    {
        "surface_coriolis_rotation",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::SolidFraction,
        SimulationFieldMask::Momentum,
        {"surface_thermodynamic_equilibration"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceCoriolisRotation,
        kSurfaceContinuumStepGroup,
    },
    {
        "surface_rheology_drag",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::Temperature |
            SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        SimulationFieldMask::Momentum,
        {"surface_coriolis_rotation"},
        SimulationFieldMask::None,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceRheologyDrag,
        kSurfaceContinuumStepGroup,
    },
    {
        "surface_two_way_coupling",
        SimulationPassKind::Boundary,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy,
        {"surface_rheology_drag"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceTwoWayCoupling,
        kSurfaceTwoWayCouplingGroup,
    },
    {
        "surface_coupling_thermodynamic_equilibration",
        SimulationPassKind::Equilibration,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        {"surface_two_way_coupling"},
        SimulationFieldMask::None,
        SimulationFieldMask::TotalEnthalpy,
        SimulationPassIdentifier::SurfaceCouplingThermodynamicEquilibration,
        kSurfaceTwoWayCouplingGroup,
    },
    {
        "surface_coupling_reflux",
        SimulationPassKind::Boundary,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::BoundaryLedger | SimulationFieldMask::SolidFraction |
            SimulationFieldMask::MaterialPhase,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::Momentum | SimulationFieldMask::TotalEnthalpy |
            SimulationFieldMask::BoundaryLedger,
        {"surface_coupling_thermodynamic_equilibration"},
        SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::None,
        SimulationPassIdentifier::SurfaceCouplingReflux,
        kSurfaceCouplingRefluxGroup,
    },
    {
        "surface_reflux_thermodynamic_equilibration",
        SimulationPassKind::Equilibration,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy,
        SimulationFieldMask::Temperature | SimulationFieldMask::SolidFraction | SimulationFieldMask::MaterialPhase,
        {"surface_coupling_reflux"},
        SimulationFieldMask::None,
        SimulationFieldMask::TotalEnthalpy,
        SimulationPassIdentifier::SurfaceRefluxThermodynamicEquilibration,
        kSurfaceCouplingRefluxGroup,
    },
    {
        "surface_radiative_cooling",
        SimulationPassKind::Process,
        SimulationFieldMask::FluidDepth | SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget |
            SimulationFieldMask::MaterialPhase,
        SimulationFieldMask::TotalEnthalpy | SimulationFieldMask::RadiativeBudget,
        {"surface_reflux_thermodynamic_equilibration"},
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
        {"surface_reflux_thermodynamic_equilibration"},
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

// The identifiers are grouped by their owning dispatch switch, with radiogenic heating added separately.
constexpr std::uint64_t dispatchIdentifierRange(
    SimulationPassIdentifier first,
    SimulationPassIdentifier last
) noexcept {
    return (simulationPassIdentifierBit(last) << 1U) - simulationPassIdentifierBit(first);
}

constexpr std::uint64_t kPlanetStepDispatchBindings = dispatchIdentifierRange(
    SimulationPassIdentifier::PlanetEdgeFlux, SimulationPassIdentifier::PlanetCrustalDifferentiationAndIsostasy
) | simulationPassIdentifierBit(SimulationPassIdentifier::PlanetRadiogenicHeating);
constexpr std::uint64_t kPlanetJumpDispatchBindings = dispatchIdentifierRange(
    SimulationPassIdentifier::PlanetRadiativeJumpMantleLateralDiffusion,
    SimulationPassIdentifier::PlanetRadiativeJumpDifferentiationAndIsostasy
) | simulationPassIdentifierBit(SimulationPassIdentifier::PlanetRadiativeJumpRadiogenicHeating);
constexpr std::uint64_t kSurfaceJumpDispatchBindings = dispatchIdentifierRange(
    SimulationPassIdentifier::SurfaceRadiativeCooling, SimulationPassIdentifier::SurfaceAnchorInteriorEquilibration
);
constexpr std::uint64_t kSurfaceStepDispatchBindings = dispatchIdentifierRange(
    SimulationPassIdentifier::SurfaceContinuumStep, SimulationPassIdentifier::SurfaceRefluxThermodynamicEquilibration
) | kSurfaceJumpDispatchBindings;

std::string findGraphDispatchBindingError(
    const CompiledSimulationGraph& graph,
    std::string_view graphName,
    std::span<const SimulationPassSpecification> productionSpecifications,
    std::uint64_t supportedDispatchBindings
) {
    if (!graph.isValid || graph.orderedPasses.size() != graph.activeDispatchFlags.size() ||
        graph.orderedPasses.size() != graph.enabledFlags.size()) {
        return std::string(graphName) + ": Invalid compiled graph.";
    }
    std::uint64_t declaredBindings = 0ULL;
    std::uint64_t enabledBindings = 0ULL;
    std::uint64_t activeBindings = 0ULL;
    for (std::size_t index = 0U; index < graph.orderedPasses.size(); ++index) {
        const auto& specification = graph.orderedPasses[index];
        const auto expected = std::find_if(
            productionSpecifications.begin(), productionSpecifications.end(),
            [&](const auto& canonical) { return canonical.identifier == specification.identifier; }
        );
        const std::uint64_t binding = simulationPassIdentifierBit(specification.passIdentifier);
        if ((binding & supportedDispatchBindings) == 0ULL || (binding & declaredBindings) != 0ULL ||
            expected == productionSpecifications.end() || specification != *expected) {
            return std::string(graphName) + ": No GPU dispatch binding for pass '" +
                std::string(specification.identifier) + "'.";
        }
        declaredBindings |= binding;
        if (graph.enabledFlags[index] != 0U) {
            enabledBindings |= binding;
        }
        if (graph.activeDispatchFlags[index] != 0U) {
            activeBindings |= binding;
        }
    }
    if (declaredBindings != supportedDispatchBindings || enabledBindings != graph.enabledPassIdentifierMask ||
        activeBindings != graph.activeDispatchPassIdentifierMask || (activeBindings & ~enabledBindings) != 0ULL) {
        return std::string(graphName) + ": Incomplete or inconsistent GPU dispatch bindings.";
    }
    return {};
}

std::string findProductionSimulationPlanDispatchBindingError(const CompiledProductionSimulationPlan& plan) {
    if (auto error = findGraphDispatchBindingError(
            plan.planetStepGraph, "PlanetStep", kProductionPlanetStepPasses, kPlanetStepDispatchBindings
        ); !error.empty()) {
        return error;
    }
    if (auto error = findGraphDispatchBindingError(
            plan.planetRadiativeJumpGraph, "PlanetRadiativeJump", kProductionPlanetRadiativeJumpPasses,
            kPlanetJumpDispatchBindings
        ); !error.empty()) {
        return error;
    }
    if (auto error = findGraphDispatchBindingError(
            plan.surfaceStepGraph, "SurfaceStep", kProductionSurfaceStepPasses, kSurfaceStepDispatchBindings
        ); !error.empty()) {
        return error;
    }
    return findGraphDispatchBindingError(
        plan.surfaceRadiativeJumpGraph, "SurfaceRadiativeJump", kProductionSurfaceRadiativeJumpPasses,
        kSurfaceJumpDispatchBindings
    );
}

std::vector<std::string_view> collectDisabledProcessesForPlanetStep(
    const SimulationPlanToggleState& toggleState,
    std::span<const SimulationPassSpecification> passSpecifications
) {
    auto containsIdentifier = [&](std::string_view identifier) noexcept -> bool {
        for (const SimulationPassSpecification& passSpecification : passSpecifications) {
            if (passSpecification.identifier == identifier) {
                return true;
            }
        }
        return false;
    };
    std::vector<std::string_view> disabledIdentifiers;
    disabledIdentifiers.reserve(7U);
    if (!toggleState.enableTwoLayerMantleConvection && containsIdentifier("planet_mantle_lateral_diffusion")) {
        disabledIdentifiers.push_back("planet_mantle_lateral_diffusion");
    }
    if (!toggleState.enableRadiativeCoolingToSpace && containsIdentifier("planet_radiative_cooling")) {
        disabledIdentifiers.push_back("planet_radiative_cooling");
    }
    if (!toggleState.enableSolarInsolation && containsIdentifier("planet_solar_insolation")) {
        disabledIdentifiers.push_back("planet_solar_insolation");
    }
    if (!toggleState.enableRadiogenicDecay && containsIdentifier("planet_radiogenic_heating")) {
        disabledIdentifiers.push_back("planet_radiogenic_heating");
    }
    if (!toggleState.enableInteriorGeothermalHeat && containsIdentifier("planet_interior_geothermal")) {
        disabledIdentifiers.push_back("planet_interior_geothermal");
    }
    if (!toggleState.enableCoriolisForce && containsIdentifier("planet_coriolis_rotation")) {
        disabledIdentifiers.push_back("planet_coriolis_rotation");
    }
    if (!toggleState.enableDifferentiationAndIsostasy &&
        containsIdentifier("planet_crustal_differentiation_and_isostasy")) {
        disabledIdentifiers.push_back("planet_crustal_differentiation_and_isostasy");
    }
    return disabledIdentifiers;
}

std::vector<std::string_view> collectDisabledProcessesForPlanetRadiativeJump(
    const SimulationPlanToggleState& toggleState,
    std::span<const SimulationPassSpecification> passSpecifications
) {
    auto containsIdentifier = [&](std::string_view identifier) noexcept -> bool {
        for (const SimulationPassSpecification& passSpecification : passSpecifications) {
            if (passSpecification.identifier == identifier) {
                return true;
            }
        }
        return false;
    };
    std::vector<std::string_view> disabledIdentifiers;
    disabledIdentifiers.reserve(6U);
    if (!toggleState.enableTwoLayerMantleConvection &&
        containsIdentifier("planet_radiative_jump_mantle_lateral_diffusion")) {
        disabledIdentifiers.push_back("planet_radiative_jump_mantle_lateral_diffusion");
    }
    if (!toggleState.enableRadiativeCoolingToSpace && containsIdentifier("radiative_cooling_jump")) {
        disabledIdentifiers.push_back("radiative_cooling_jump");
    }
    if (!toggleState.enableSolarInsolation && containsIdentifier("solar_insolation_jump")) {
        disabledIdentifiers.push_back("solar_insolation_jump");
    }
    if (!toggleState.enableRadiogenicDecay && containsIdentifier("planet_radiative_jump_radiogenic_heating")) {
        disabledIdentifiers.push_back("planet_radiative_jump_radiogenic_heating");
    }
    if (!toggleState.enableInteriorGeothermalHeat && containsIdentifier("planet_interior_geothermal")) {
        disabledIdentifiers.push_back("planet_interior_geothermal");
    }
    if (!toggleState.enableDifferentiationAndIsostasy &&
        containsIdentifier("planet_radiative_jump_differentiation_and_isostasy")) {
        disabledIdentifiers.push_back("planet_radiative_jump_differentiation_and_isostasy");
    }
    return disabledIdentifiers;
}

std::vector<std::string_view> collectDisabledProcessesForSurface(
    const SimulationPlanToggleState& toggleState,
    std::span<const SimulationPassSpecification> passSpecifications
) {
    auto containsIdentifier = [&](std::string_view identifier) noexcept -> bool {
        for (const SimulationPassSpecification& passSpecification : passSpecifications) {
            if (passSpecification.identifier == identifier) {
                return true;
            }
        }
        return false;
    };
    std::vector<std::string_view> disabledIdentifiers;
    disabledIdentifiers.reserve(5U);
    if (!toggleState.enableCoriolisForce && containsIdentifier("surface_coriolis_rotation")) {
        disabledIdentifiers.push_back("surface_coriolis_rotation");
    }
    if (!toggleState.enableRadiativeCoolingToSpace && containsIdentifier("surface_radiative_cooling")) {
        disabledIdentifiers.push_back("surface_radiative_cooling");
    }
    if (!toggleState.enableSolarInsolation && containsIdentifier("surface_solar_insolation")) {
        disabledIdentifiers.push_back("surface_solar_insolation");
    }
    if (!toggleState.enableInteriorGeothermalHeat && containsIdentifier("surface_interior_geothermal")) {
        disabledIdentifiers.push_back("surface_interior_geothermal");
    }
    if (!toggleState.enableInteriorGeothermalHeat && containsIdentifier("surface_anchor_interior_step")) {
        disabledIdentifiers.push_back("surface_anchor_interior_step");
    }
    return disabledIdentifiers;
}

} // namespace

std::span<const SimulationPassSpecification> productionPlanetStepPassSpecifications() noexcept {
    return kProductionPlanetStepPasses;
}

std::span<const SimulationPassSpecification> productionPlanetRadiativeJumpPassSpecifications() noexcept {
    return kProductionPlanetRadiativeJumpPasses;
}

std::span<const SimulationPassSpecification> productionSurfaceStepPassSpecifications() noexcept {
    return kProductionSurfaceStepPasses;
}

std::span<const SimulationPassSpecification> productionSurfaceRadiativeJumpPassSpecifications() noexcept {
    return kProductionSurfaceRadiativeJumpPasses;
}

SimulationPlanToggleState extractSimulationPlanToggleState(
    const planet::PlanetConfiguration& configuration
) noexcept {
    const auto& interiorConfiguration = configuration.interiorConfiguration;
    const auto& astronomyConfiguration = configuration.astronomyConfiguration;
    SimulationPlanToggleState toggleState{};
    toggleState.enableRadiativeCoolingToSpace = configuration.enableRadiativeCoolingToSpace;
    // Solar heating (#143) and mantle radiogenic decay (#166) operate independently of longwave cooling and geothermal exchange.
    toggleState.enableSolarInsolation = astronomyConfiguration.enableSolarInsolation;
    toggleState.enableCoriolisForce = astronomyConfiguration.enableCoriolisForce;
    toggleState.enableInteriorGeothermalHeat = interiorConfiguration.enableInteriorGeothermalHeat;
    toggleState.enableRadiogenicDecay = interiorConfiguration.enableRadiogenicDecay;
    toggleState.enableCrustalGrowth =
        interiorConfiguration.enableInteriorGeothermalHeat && interiorConfiguration.enableCrustalGrowth;
    toggleState.enableMantleConvectionAndPlumes =
        interiorConfiguration.enableInteriorGeothermalHeat && interiorConfiguration.enableMantleConvectionAndPlumes;
    toggleState.enableTwoLayerMantleConvection =
        interiorConfiguration.enableInteriorGeothermalHeat &&
        interior::isTwoLayerMantleConvectionActive(interiorConfiguration);
    toggleState.enableDifferentiationAndIsostasy =
        interiorConfiguration.enableInteriorGeothermalHeat && interiorConfiguration.enableDifferentiationAndIsostasy;
    return toggleState;
}

CompiledSimulationGraph compileProductionPlanetStepGraph(const SimulationPlanToggleState& toggleState) {
    const std::vector<std::string_view> disabledProcesses =
        collectDisabledProcessesForPlanetStep(toggleState, kProductionPlanetStepPasses);
    return compileSimulationGraph(kProductionPlanetStepPasses, disabledProcesses);
}

CompiledSimulationGraph compileProductionPlanetRadiativeJumpGraph(const SimulationPlanToggleState& toggleState) {
    const std::vector<std::string_view> disabledProcesses =
        collectDisabledProcessesForPlanetRadiativeJump(toggleState, kProductionPlanetRadiativeJumpPasses);
    return compileSimulationGraph(kProductionPlanetRadiativeJumpPasses, disabledProcesses);
}

CompiledSimulationGraph compileProductionSurfaceStepGraph(const SimulationPlanToggleState& toggleState) {
    const std::vector<std::string_view> disabledProcesses =
        collectDisabledProcessesForSurface(toggleState, kProductionSurfaceStepPasses);
    return compileSimulationGraph(kProductionSurfaceStepPasses, disabledProcesses);
}

CompiledSimulationGraph compileProductionSurfaceRadiativeJumpGraph(const SimulationPlanToggleState& toggleState) {
    const std::vector<std::string_view> disabledProcesses =
        collectDisabledProcessesForSurface(toggleState, kProductionSurfaceRadiativeJumpPasses);
    return compileSimulationGraph(kProductionSurfaceRadiativeJumpPasses, disabledProcesses);
}

CompiledProductionSimulationPlan compileProductionSimulationPlanFromSpecifications(
    const SimulationPlanToggleState& toggleState,
    std::span<const SimulationPassSpecification> planetStepSpecifications,
    std::span<const SimulationPassSpecification> planetRadiativeJumpSpecifications,
    std::span<const SimulationPassSpecification> surfaceStepSpecifications,
    std::span<const SimulationPassSpecification> surfaceRadiativeJumpSpecifications
) {
    CompiledProductionSimulationPlan plan{};
    plan.toggleState = toggleState;

    const std::vector<std::string_view> disabledPlanetStep =
        collectDisabledProcessesForPlanetStep(toggleState, planetStepSpecifications);
    const std::vector<std::string_view> disabledPlanetJump =
        collectDisabledProcessesForPlanetRadiativeJump(toggleState, planetRadiativeJumpSpecifications);
    const std::vector<std::string_view> disabledSurfaceStep =
        collectDisabledProcessesForSurface(toggleState, surfaceStepSpecifications);
    const std::vector<std::string_view> disabledSurfaceJump =
        collectDisabledProcessesForSurface(toggleState, surfaceRadiativeJumpSpecifications);

    plan.planetStepGraph = compileSimulationGraph(planetStepSpecifications, disabledPlanetStep);
    plan.planetRadiativeJumpGraph = compileSimulationGraph(planetRadiativeJumpSpecifications, disabledPlanetJump);
    plan.surfaceStepGraph = compileSimulationGraph(surfaceStepSpecifications, disabledSurfaceStep);
    plan.surfaceRadiativeJumpGraph = compileSimulationGraph(surfaceRadiativeJumpSpecifications, disabledSurfaceJump);

    if (!plan.planetStepGraph.isValid) {
        plan.errorMessage = "PlanetStep: " + plan.planetStepGraph.errorMessage;
        return plan;
    }
    if (!plan.planetRadiativeJumpGraph.isValid) {
        plan.errorMessage = "PlanetRadiativeJump: " + plan.planetRadiativeJumpGraph.errorMessage;
        return plan;
    }
    if (!plan.surfaceStepGraph.isValid) {
        plan.errorMessage = "SurfaceStep: " + plan.surfaceStepGraph.errorMessage;
        return plan;
    }
    if (!plan.surfaceRadiativeJumpGraph.isValid) {
        plan.errorMessage = "SurfaceRadiativeJump: " + plan.surfaceRadiativeJumpGraph.errorMessage;
        return plan;
    }

    plan.errorMessage = findProductionSimulationPlanDispatchBindingError(plan);
    plan.isValid = plan.errorMessage.empty();
    return plan;
}

CompiledProductionSimulationPlan compileProductionSimulationPlan(
    const SimulationPlanToggleState& toggleState
) {
    return compileProductionSimulationPlanFromSpecifications(
        toggleState,
        kProductionPlanetStepPasses,
        kProductionPlanetRadiativeJumpPasses,
        kProductionSurfaceStepPasses,
        kProductionSurfaceRadiativeJumpPasses
    );
}

CompiledProductionSimulationPlan compileProductionSimulationPlan(
    const planet::PlanetConfiguration& configuration
) {
    return compileProductionSimulationPlan(extractSimulationPlanToggleState(configuration));
}

CompiledSimulationGraph buildCanonicalPlanetStepGraph(
    std::span<const std::string_view> disabledProcessIdentifiers
) {
    return compileSimulationGraph(kProductionPlanetStepPasses, disabledProcessIdentifiers);
}

CompiledSimulationGraph buildCanonicalRadiativeJumpGraph(
    std::span<const std::string_view> disabledProcessIdentifiers
) {
    return compileSimulationGraph(kProductionPlanetRadiativeJumpPasses, disabledProcessIdentifiers);
}

CompiledSimulationGraph buildCanonicalSurfaceStepGraph(
    std::span<const std::string_view> disabledProcessIdentifiers
) {
    return compileSimulationGraph(kProductionSurfaceStepPasses, disabledProcessIdentifiers);
}

} // namespace derivean::simulation::pipeline
