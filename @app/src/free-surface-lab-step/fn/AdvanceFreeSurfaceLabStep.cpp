#include "free-surface-lab-step/fn/AdvanceFreeSurfaceLabStep.hpp"

#include "connected-thermoelastic-skin/fn/ReadConnectedThermoelasticSkin.hpp"
#include "free-surface-crack-growth/constant/FreeSurfaceCrackSpecimen.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "free-surface-neighbor-edge-crack/constant/FreeSurfaceNeighborEdgeCrackFixture.hpp"
#include "free-surface-thermal-onset/constant/FreeSurfaceThermalStrength.hpp"
#include "free-surface-thermal-onset/fn/ObserveFreeSurfaceThermalOnset.hpp"
#include "layered-cooling-channel/fn/AdvanceLayeredChannel.hpp"
#include "live-cooling-lid/fn/AdvanceLiveCoolingLid.hpp"
#include "post-impact-lid-bond/constant/OlivineCleavage.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "silicate-elasticity/constant/ForsteriteThermalExpansion.hpp"

#include <array>
#include <span>
#include <utility>

namespace derivean::application::freeSurfaceLab {

bool advanceFreeSurfaceLabStep(
    simulation::layeredCoolingChannel::LayeredCoolingChannelState& state,
    simulation::layeredCoolingChannel::LayeredCoolingChannelState& trial,
    simulation::layeredCoolingChannel::LayeredCoolingChannelWorkspace& workspace,
    freeSurfaceThermalOnset::FreeSurfaceThermalOnsetHistory& thermalOnset,
    simulation::liveCoolingLid::LiveCoolingLidState& liveLid, double nextTimeSeconds) {
    using namespace simulation::silicateElasticity;
    constexpr simulation::liveCoolingLid::LiveCoolingLidParameters lidParameters{
        channelGeometry.cellLengthMeters, channelGeometry.widthMeters, forsteriteYoungModulusPascalsAt1200Kelvin,
        simulation::postImpact::olivineSingleCleavageSurfaceEnergyJoulesPerSquareMeter,
        // Reuse the deeper of the lab's prepared edge flaws as the starting geometry.
        freeSurfaceNeighborEdgeCrack::preparedDepthFractions.back(), freeSurfaceCrackSpecimen.cell,
        {freeSurfaceThermalOnset::lowerCoolingTensileStrengthPascals, freeSurfaceThermalOnset::upperCoolingTensileStrengthPascals},
    };
    if (!advanceLayeredChannel(channelGeometry, columnProperties, state, simulationStepSeconds, trial, workspace)) return false;

    std::array<simulation::thermoelasticRestraint::ThermoelasticSection, channelCellCount> sections{};
    const bool connected = simulation::connectedThermoelasticSkin::readConnectedThermoelasticSkin(
        trial, columnProperties, forsteriteLinearThermalExpansionPerKelvinAt1200Kelvin,
        lidParameters.youngModulusPascals, sections);
    using SectionSpan = std::span<const simulation::thermoelasticRestraint::ThermoelasticSection>;
    const auto updated = advanceLiveCoolingLid(liveLid, connected ? SectionSpan{sections} : SectionSpan{},
        lidParameters, nextTimeSeconds);
    if (!updated) return false;
    if (connected) freeSurfaceThermalOnset::observeFreeSurfaceThermalOnset(thermalOnset, sections, nextTimeSeconds);
    liveLid = *updated;
    std::swap(state, trial);
    return true;
}

} // namespace derivean::application::freeSurfaceLab
