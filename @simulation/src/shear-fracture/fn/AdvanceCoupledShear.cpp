#include "shear-fracture/fn/AdvanceCoupledShear.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::simulation::shearFracture {

namespace {

[[nodiscard]] double contactArea(const ShearContactLoading& loading) noexcept {
    return loading.sharedSolidDepthMeters * loading.strikeLengthMeters;
}

[[nodiscard]] double supportArea(const CoupledShearReading& state) noexcept {
    // One bank spring uses the rim's largest engaged cross-section as its area proxy.
    double largestArea = 0.0;
    for (const auto& contact : state.contacts) {
        largestArea = std::max(largestArea, contactArea(contact.loading));
    }
    return largestArea;
}

[[nodiscard]] double trialExtension(const ShearContactReading& contact, std::size_t bandIndex,
                                    double supportOffsetMeters) noexcept {
    const auto& load = contact.loading;
    return load.imposedOffsetMeters - contact.bands[bandIndex].slipMeters -
           load.directionFromSharedBank * supportOffsetMeters;
}

[[nodiscard]] double contactStress(const ShearContactReading& contact, std::size_t bandIndex,
                                   double supportOffsetMeters, double stiffness) noexcept {
    const double trial = stiffness * trialExtension(contact, bandIndex, supportOffsetMeters);
    const double limit = contact.loading.frictionLimitsPascals[bandIndex];
    return contact.bands[bandIndex].fractureAgeSeconds ? std::clamp(trial, -limit, limit) : trial;
}

[[nodiscard]] double forceBalancedOffset(const CoupledShearReading& state, double stiffness,
                                         double gravitationalStiffness) noexcept {
    const double sharedArea = supportArea(state);
    if (sharedArea == 0.0) {
        return 0.0;
    }
    double lower = 0.0;
    double upper = 0.0;
    double weightedOffset = 0.0;
    const double foundationStiffness = sharedArea * stiffness + gravitationalStiffness;
    double totalArea = foundationStiffness / stiffness;
    for (const auto& contact : state.contacts) {
        const double area = contactArea(contact.loading);
        if (area == 0.0) {
            continue;
        }
        totalArea += area;
        for (std::size_t band = 0; band < contact.bands.size(); ++band) {
            const double offset = contact.loading.directionFromSharedBank * trialExtension(contact, band, 0.0);
            lower = std::min(lower, offset);
            upper = std::max(upper, offset);
            weightedOffset += 0.5 * area * offset;
        }
    }
    const double stuckOffset = weightedOffset / totalArea;
    const auto forceResidual = [&](double offset) {
        double residual = -foundationStiffness * offset;
        for (const auto& contact : state.contacts) {
            const auto& load = contact.loading;
            const double area = contactArea(load);
            if (area == 0.0) {
                continue;
            }
            residual += load.directionFromSharedBank * area *
                        std::midpoint(contactStress(contact, 0, offset, stiffness),
                                      contactStress(contact, 1, offset, stiffness));
        }
        return residual;
    };
    if (std::ranges::all_of(state.contacts, [&](const auto& contact) {
            if (contactArea(contact.loading) == 0.0) {
                return true;
            }
            for (std::size_t band = 0; band < contact.bands.size(); ++band) {
                if (contact.bands[band].fractureAgeSeconds &&
                    std::abs(stiffness * trialExtension(contact, band, stuckOffset)) >
                        contact.loading.frictionLimitsPascals[band]) {
                    return false;
                }
            }
            return true;
        })) {
        return stuckOffset;
    }

    // The support keeps the residual strictly decreasing even when every band slides.
    for (unsigned iteration = 0; iteration < 64; ++iteration) {
        const double middle = std::midpoint(lower, upper);
        const double residual = forceResidual(middle);
        if (residual == 0.0 || middle == lower || middle == upper) {
            return middle;
        }
        if (residual > 0.0) {
            lower = middle;
        } else {
            upper = middle;
        }
    }
    return std::midpoint(lower, upper);
}

[[nodiscard]] double elasticEnergy(const CoupledShearReading& state, double stiffness) noexcept {
    double energy = 0.5 * stiffness * supportArea(state) * state.supportOffsetMeters * state.supportOffsetMeters;
    for (const auto& contact : state.contacts) {
        const double area = contactArea(contact.loading);
        if (area == 0.0) {
            continue;
        }
        for (std::size_t band = 0; band < contact.bands.size(); ++band) {
            const double extension = trialExtension(contact, band, state.supportOffsetMeters);
            energy += 0.25 * stiffness * area * extension * extension;
        }
    }
    return energy;
}

[[nodiscard]] double gravitationalEnergy(double offset, double gravitationalStiffness) noexcept {
    return 0.5 * gravitationalStiffness * offset * offset;
}

[[nodiscard]] double storedEnergy(const ShearWork& work) noexcept {
    return work.elasticEnergyJoules + work.gravitationalEnergyJoules;
}

[[nodiscard]] double relax(CoupledShearReading& state, double stiffness, double gravitationalStiffness) noexcept {
    state.supportOffsetMeters = forceBalancedOffset(state, stiffness, gravitationalStiffness);
    double frictionHeat = 0.0;
    for (auto& contact : state.contacts) {
        const double area = contactArea(contact.loading);
        for (std::size_t index = 0; index < contact.bands.size(); ++index) {
            auto& band = contact.bands[index];
            band.stressPascals = area > 0.0 ? contactStress(contact, index, state.supportOffsetMeters, stiffness) : 0.0;
            if (area == 0.0 || !band.fractureAgeSeconds) {
                continue;
            }
            const double extension = trialExtension(contact, index, state.supportOffsetMeters);
            const double trialStress = stiffness * extension;
            if (trialStress == band.stressPascals) {
                continue;
            }
            const double increment = (trialStress - band.stressPascals) / stiffness;
            band.slipMeters += increment;
            frictionHeat += 0.5 * area * std::abs(increment * band.stressPascals);
        }
    }
    state.work.elasticEnergyJoules = elasticEnergy(state, stiffness);
    state.work.gravitationalEnergyJoules = gravitationalEnergy(state.supportOffsetMeters, gravitationalStiffness);
    state.work.frictionHeatJoules += frictionHeat;
    return frictionHeat;
}

void fractureLoadedBands(CoupledShearReading& state, double stiffness, double separationWork, double fractureAge,
                         bool holdPrimaryContact, double gravitationalStiffness) noexcept {
    // Try the primary contact first, shallow before deep, and restart after each event.
    const std::size_t bandCount = state.contacts.size() * state.contacts.front().bands.size();
    for (std::size_t event = 0; event < bandCount; ++event) {
        bool fractured = false;
        for (std::size_t index = holdPrimaryContact ? 1 : 0; index < state.contacts.size() && !fractured; ++index) {
            const auto& contact = state.contacts[index];
            const double cost = 0.5 * contactArea(contact.loading) * separationWork;
            for (std::size_t band = 0; band < contact.bands.size(); ++band) {
                if (contact.bands[band].fractureAgeSeconds ||
                    std::abs(contact.bands[band].stressPascals) <= contact.loading.frictionLimitsPascals[band]) {
                    continue;
                }
                auto candidate = state;
                auto& fracturedBand = candidate.contacts[index].bands[band];
                fracturedBand.fractureAgeSeconds = fractureAge;
                const double frictionHeat = relax(candidate, stiffness, gravitationalStiffness);
                const double available = (storedEnergy(state.work) - storedEnergy(candidate.work)) - frictionHeat;
                if (available < cost) {
                    continue;
                }
                fracturedBand.stressBeforeFracturePascals = contact.bands[band].stressPascals;
                fracturedBand.availableFractureWorkJoules = available;
                fracturedBand.requiredFractureWorkJoules = cost;
                candidate.work.fractureWorkJoules += cost;
                candidate.work.releasedMechanicalEnergyJoules += available - cost;
                if (band == 0) {
                    candidate.contacts[index].deeperStressChangeAtShallowFracturePascals =
                        candidate.contacts[index].bands[1].stressPascals - contact.bands[1].stressPascals;
                }
                if (index == 0 && !contact.bands.front().fractureAgeSeconds &&
                    !contact.bands.back().fractureAgeSeconds) {
                    candidate.neighborShallowStressChangeAtPrimaryFracturePascals =
                        candidate.contacts[1].bands.front().stressPascals -
                        state.contacts[1].bands.front().stressPascals;
                }
                state = candidate;
                fractured = true;
                break;
            }
        }
        if (!fractured) {
            break;
        }
    }
}

} // namespace

CoupledShearReading advanceCoupledShear(CoupledShearReading state,
                                        const std::array<ShearContactLoading, maximumCoupledShearContacts>& loading,
                                        double stiffness, double separationWork, std::optional<double> fractureAge,
                                        bool holdPrimaryContact, double gravitationalStiffness) noexcept {
    // Growing or eroding the engaged thickness changes its elastic energy even at fixed coordinates.
    for (std::size_t index = 0; index < loading.size(); ++index) {
        auto& current = state.contacts[index].loading;
        current.sharedSolidDepthMeters = loading[index].sharedSolidDepthMeters;
        current.strikeLengthMeters = loading[index].strikeLengthMeters;
        current.directionFromSharedBank = loading[index].directionFromSharedBank;
        current.frictionLimitsPascals = loading[index].frictionLimitsPascals;
    }
    const double restrainedEnergy =
        elasticEnergy(state, stiffness) + gravitationalEnergy(state.supportOffsetMeters, gravitationalStiffness);
    state.work.confinementWorkJoules += restrainedEnergy - storedEnergy(state.work);
    const double confinementHeat = relax(state, stiffness, gravitationalStiffness);
    const double restedEnergy = storedEnergy(state.work);
    state.work.releasedMechanicalEnergyJoules += std::max(0.0, restrainedEnergy - restedEnergy - confinementHeat);

    // Incremental displacement work equals the change in spring energy plus slip dissipation.
    for (std::size_t index = 0; index < loading.size(); ++index) {
        state.contacts[index].loading.imposedOffsetMeters = loading[index].imposedOffsetMeters;
    }
    const double drivingHeat = relax(state, stiffness, gravitationalStiffness);
    state.work.drivingWorkJoules += storedEnergy(state.work) - restedEnergy + drivingHeat;
    if (fractureAge) {
        fractureLoadedBands(state, stiffness, separationWork, *fractureAge, holdPrimaryContact, gravitationalStiffness);
    }
    return state;
}

} // namespace derivean::simulation::shearFracture
