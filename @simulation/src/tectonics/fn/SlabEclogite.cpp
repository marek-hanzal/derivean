#include "tectonics/fn/SlabPathInternal.hpp"

#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/MaficReaction.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace derivean::tectonics {
namespace {

inline double flerp(double a, double b, double t) { return std::fma(t, b - a, a); }

inline double rampMeanFast(double left, double right, double onset, double end, double invWidth, double invSpan) {
    if (right <= onset) return 0.0;
    if (left >= end) return 1.0;
    const double low = std::clamp(left, onset, end);
    const double high = std::clamp(right, onset, end);
    const double mean = (0.5 * (low + high) - onset) * invWidth;
    if (invSpan == 0.0) return mean;
    return ((high - low) * mean + std::max(0.0, right - end)) * invSpan;
}

double eclogiteShare(const SlabPathIntake& intake, double nearM, double farM, double descent) {
    const auto& rock = intake.material;
    if (rock.basalt <= 0.0) return 0.0;
    // Chapman et al. (2019), Fig. 1, credits/planet.md. Anchor the
    // fluid-present specific-volume transition to the cool and warm
    // neutral-density crossings, then use the model's basalt and eclogite.
    const double kelvin = intake.basaltKelvin;
    const double warm = std::clamp((kelvin - 823.15) * 0.01, 0.0, 1.0);
    const double neutral = flerp(2.5e9, 2.0e9, warm);
    constexpr double Width = 0.8e9;
    constexpr double InvWidth = 1.0 / Width;
    constexpr double NeutralShare = (petrology::MantleDensity - petrology::BasaltDensity)
                                  / (petrology::MantleDensity * (1.0 - petrology::BasaltDensity / petrology::ResidualDensity));
    const double onset = neutral - Width * NeutralShare;
    const double end = onset + Width;
    const double top = intake.basaltTopPressurePa;
    const double base = intake.basaltBasePressurePa;
    const double pressurePerPathMetre = physics::Gravity * petrology::MantleDensity * descent;
    const double near = nearM * pressurePerPathMetre, far = farM * pressurePerPathMetre;
    if (base + far <= onset) return 0.0;

    // Ahrens & Schubert (1975); Austrheim (1987); Rubie (1990); Hacker et al. (2003), credits/planet.md.
    const double wetMass = physics::LiquidEquivalentDensity
        * (rock.shallowWater + rock.buriedWater + rock.shallowFluidWater + rock.buriedFluidWater);
    const double threshold = petrology::BasaltDensity * rock.basalt * petrology::EclogiteCatalyticWaterFraction;
    double qualified;
    if (wetMass <= 0.0) {
        qualified = std::clamp((kelvin - 873.15) * 0.005, 0.0, 1.0);
    } else if (wetMass >= threshold) {
        qualified = std::clamp((kelvin - 423.15) * (1.0 / 150.0), 0.0, 1.0);
    } else {
        const double wetShare = wetMass / threshold;
        const double wet = std::clamp((kelvin - 423.15) * (1.0 / 150.0), 0.0, 1.0);
        const double dry = std::clamp((kelvin - 873.15) * 0.005, 0.0, 1.0);
        qualified = flerp(dry, wet, wetShare);
    }
    if (qualified == 0.0 || top + near >= end) return qualified;

    const double invSpan = base > top ? 1.0 / (base - top) : 0.0;
    const auto at = [&](double burial) { return rampMeanFast(top + burial, base + burial, onset, end, InvWidth, invSpan); };
    if (near == far) return qualified * at(near);
    std::array knots{near, far, std::clamp(onset - top, near, far), std::clamp(onset - base, near, far),
                     std::clamp(end - top, near, far), std::clamp(end - base, near, far)};
    auto cmpSwap = [&](std::size_t i, std::size_t j) {
        if (knots[i] > knots[j]) std::swap(knots[i], knots[j]);
    };
    cmpSwap(1, 2); cmpSwap(4, 5);
    cmpSwap(0, 2); cmpSwap(3, 5);
    cmpSwap(0, 1); cmpSwap(3, 4); cmpSwap(2, 5);
    cmpSwap(0, 3); cmpSwap(1, 4);
    cmpSwap(2, 4); cmpSwap(1, 3);
    cmpSwap(2, 3);
    double integral = 0.0;
    double fa = at(knots[0]);
    for (std::size_t i = 1; i < knots.size(); ++i) {
        const double a = knots[i - 1], b = knots[i];
        if (a == b) continue;
        const double fb = at(b);
        integral += (b - a) * (fa + 4.0 * at(0.5 * (a + b)) + fb);
        fa = fb;
    }
    return qualified * std::clamp(integral / (6.0 * (far - near)), 0.0, 1.0);
}

} // namespace

double attachedSlabExcess(const SlabPathIntake& intake, double nearM, double farM, double descent) {
    const auto& rock = intake.material;
    const double eclogite = eclogiteShare(intake, nearM, farM, descent);
    // Phase change reduces the displaced volume at fixed original mafic
    // mass. The ledger always carries original lithology equivalents.
    const double basaltExcess = rock.basalt * (petrology::BasaltDensity - petrology::MantleDensity + eclogite * petrology::MantleDensity
                                               * (1.0 - petrology::BasaltDensity / petrology::ResidualDensity));
    const double sedimentMass = rock.basaltSediment * petrology::BasaltDensity + rock.felsicSediment * petrology::FelsicDensity;
    const double sedimentExcess = sedimentMass * (1.0 - petrology::MantleDensity / petrology::SedimentDensity);
    const double residueExcess = rock.residue * petrology::BasaltDensity * (1.0 - petrology::MantleDensity / petrology::ResidualDensity);
    return basaltExcess + sedimentExcess + residueExcess + intake.thermalExcessKg;
}

} // namespace derivean::tectonics
