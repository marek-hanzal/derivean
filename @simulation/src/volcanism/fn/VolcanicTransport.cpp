#include "volcanism/fn/VolcanicFlowStep.hpp"

#include "petrology/fn/MeltHeat.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::volcanism {
namespace {

constexpr double DenseRockKgM3 = 2600.0;
constexpr double DebrisKgM3 = 1500.0;

double skinShare(double depth) {
    return depth > 0.0 ? petrology::meltSkinDepth(depth) / depth : 0.0;
}

double kelvinOr(double node, double core) { return node > 0.0 ? node : core; }

} // namespace

double volcanicMobileHeight(VolcanicFlowKind kind, double denseM3) {
    return denseM3 / VolcanicCellArea * (kind == VolcanicFlowKind::Lava ? 1.0 : DenseRockKgM3 / DebrisKgM3);
}

double volcanicHydraulicDepth(VolcanicFlowKind kind, double volume) {
    const double mean = volcanicMobileHeight(kind, volume);
    if (kind != VolcanicFlowKind::Lava) return mean;
    // Narrow supply resolves as an occupied fraction of a cell. A thicker sheet spreads
    // across the cell. Bulk volume is preserved while the channel supplies local head.
    const double occupiedWidth = std::min(VolcanicFlowCellM, 8.0 + 24.0 * std::sqrt(mean));
    return mean * VolcanicFlowCellM / occupiedWidth;
}

void mixVolcanicMobile(VolcanicMobile& into, const VolcanicMobile& incoming, double volume, bool solidCrust) {
    if (!(volume > 0.0)) return;
    if (!(into.volumeM3 > 0.0) && (incoming.silicaMassFraction <= 0.0 || (!solidCrust && volume == incoming.volumeM3))) {
        into = incoming;
        into.volumeM3 = volume;
        return;
    }
    const double combined = into.volumeM3 + volume;
    const double share = volume / combined;
    const double silica = std::lerp(into.silicaMassFraction, incoming.silicaMassFraction, share);
    if (silica > 0.0) {
        const auto depth = [&](double m3, bool solid) {
            return solid ? volcanicMobileHeight(VolcanicFlowKind::Lava, m3) : volcanicHydraulicDepth(VolcanicFlowKind::Lava, m3);
        };
        const double oldSkin = into.volumeM3 * skinShare(depth(into.volumeM3, solidCrust));
        const double incomingSkin = volume * skinShare(depth(std::max(volume, incoming.volumeM3), false));
        const double sourceSkin = oldSkin + incomingSkin;
        const double targetSkin = combined * skinShare(depth(combined, solidCrust));
        const double oldSolidus = volcanicLavaSolidus(into.silicaMassFraction);
        const double incomingSolidus = volcanicLavaSolidus(incoming.silicaMassFraction);
        const double targetSolidus = volcanicLavaSolidus(silica);
        const auto energy = [&](double a, double b, double oldMass, double incomingMass) {
            return oldMass * petrology::meltEnthalpy(kelvinOr(a, into.kelvin), oldSolidus)
                 + incomingMass * petrology::meltEnthalpy(kelvinOr(b, incoming.kelvin), incomingSolidus);
        };
        double top = energy(into.surfaceKelvin, incoming.surfaceKelvin, oldSkin, incomingSkin);
        double base = energy(into.baseKelvin, incoming.baseKelvin, oldSkin, incomingSkin);
        double core = energy(into.kelvin, incoming.kelvin, into.volumeM3 - 2.0 * oldSkin, volume - 2.0 * incomingSkin);
        // The new flow depth changes how much material the skin nodes stand for. Move enthalpy
        // with the reassigned node mass. The total stays unchanged after a split and reunion.
        if (targetSkin <= sourceSkin) {
            const double retained = targetSkin / sourceSkin;
            core += (top + base) * (1.0 - retained);
            top *= retained;
            base *= retained;
        } else {
            const double transfer = core * (targetSkin - sourceSkin) / (combined - 2.0 * sourceSkin);
            top += transfer;
            base += transfer;
            core -= 2.0 * transfer;
        }
        into.surfaceKelvin = petrology::temperatureOfMelt(top / targetSkin, targetSolidus);
        into.baseKelvin = petrology::temperatureOfMelt(base / targetSkin, targetSolidus);
        into.kelvin = petrology::temperatureOfMelt(core / (combined - 2.0 * targetSkin), targetSolidus);
    } else {
        into.kelvin = std::lerp(into.kelvin, incoming.kelvin, share);
        into.surfaceKelvin = into.baseKelvin = into.kelvin;
    }
    into.headM = std::lerp(into.headM, incoming.headM, share);
    into.velocityX = std::lerp(into.velocityX, incoming.velocityX, share);
    into.velocityZ = std::lerp(into.velocityZ, incoming.velocityZ, share);
    into.silicaMassFraction = silica;
    into.exposureSeconds = std::lerp(into.exposureSeconds, incoming.exposureSeconds, share);
    into.volumeM3 = combined;
}

} // namespace derivean::volcanism
