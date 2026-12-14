#include "motion-material/fn/MaterialTrial.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"

namespace derivean::simulation::motion {
using namespace thermodynamics;
using namespace thermodynamics::mixture;

std::optional<PressureTrial> materialTrial(const Composition& composition, double pressurePascals,
                                           double temperatureKelvin) {
    auto equilibria =
        evaluateComponents(composition, pressurePascals, temperatureKelvin, EvaluationPurpose::occupiedVolume);
    if (!equilibria) {
        return {};
    }
    auto balance = sumContributions(composition, *equilibria);
    if (!balance) {
        return {};
    }
    return PressureTrial{temperatureKelvin, std::move(*equilibria), *balance};
}

std::optional<PressureTrial> meltingTrial(const Composition& composition, double pressurePascals) {
    if (composition.constituents.back().law->component != forsteriteComponent ||
        pressurePascals < composition.minimumPressurePascals || pressurePascals > composition.maximumPressurePascals) {
        return {};
    }
    const auto& law = *composition.constituents.back().law;
    const auto range = law.temperatureRange(pressurePascals, EvaluationPurpose::occupiedVolume);
    if (!range) {
        return {};
    }
    for (double temperature : range->transitionTemperaturesKelvin) {
        const auto limit = law.evaluate(pressurePascals, temperature, EvaluationPurpose::occupiedVolume);
        if (!limit || limit->intermediateSolid) {
            return {};
        }
        if (limit->upper && limit->upper->liquidMassFraction > 0) {
            auto trial = materialTrial(composition, pressurePascals, temperature);
            if (!trial || (trial->equilibria.size() == 2 && trial->equilibria.front().upper)) {
                return {};
            }
            return trial;
        }
    }
    return {};
}
} // namespace derivean::simulation::motion
