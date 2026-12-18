#include "planet-evolution/fn/InitializePlanetSurface.hpp"

#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <utility>

namespace derivean::simulation::planetEvolution {

std::expected<InitialPlanetSurface, std::string> initializePlanetSurface(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states) {
    const auto laws = thermodynamics::defaultComponentLaws();
    auto temperatures = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
        fields, states, laws, time::ExactSeconds{0}, thermalEvolution::makeDefaultThermalStepConfiguration());
    auto surface = crustalSurface::initializeCrustalSurface(fields, states, laws, temperatures);
    if (!surface) {
        return std::unexpected(std::move(surface.error()));
    }
    return InitialPlanetSurface{std::move(*surface), std::move(temperatures)};
}

} // namespace derivean::simulation::planetEvolution
