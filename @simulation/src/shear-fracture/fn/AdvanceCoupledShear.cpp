#include "shear-fracture/fn/AdvanceCoupledShear.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::simulation::shearFracture {

namespace {

[[nodiscard]] double supportDepth(const CoupledShearReading& state) noexcept {
    return std::max(state.contacts.front().loading.sharedSolidDepthMeters,
        state.contacts.back().loading.sharedSolidDepthMeters);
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

[[nodiscard]] double forceBalancedOffset(const CoupledShearReading& state, double stiffness) noexcept {
    const double depth = supportDepth(state);
    if (depth == 0.0) return 0.0;
    double lower = 0.0;
    double upper = 0.0;
    double weightedOffset = 0.0;
    double totalDepth = depth;
    for (const auto& contact : state.contacts) {
        const double contactDepth = contact.loading.sharedSolidDepthMeters;
        if (contactDepth == 0.0) continue;
        totalDepth += contactDepth;
        for (std::size_t band = 0; band < contact.bands.size(); ++band) {
            const double offset = contact.loading.directionFromSharedBank * trialExtension(contact, band, 0.0);
            lower = std::min(lower, offset);
            upper = std::max(upper, offset);
            weightedOffset += 0.5 * contactDepth * offset;
        }
    }
    const double stuckOffset = weightedOffset / totalDepth;
    const auto forceResidual = [&](double offset) {
        double residual = -depth * stiffness * offset;
        for (const auto& contact : state.contacts) {
            const auto& load = contact.loading;
            if (load.sharedSolidDepthMeters == 0.0) continue;
            residual += load.directionFromSharedBank * load.sharedSolidDepthMeters *
                std::midpoint(contactStress(contact, 0, offset, stiffness), contactStress(contact, 1, offset, stiffness));
        }
        return residual;
    };
    if (std::ranges::all_of(state.contacts, [&](const auto& contact) {
        if (contact.loading.sharedSolidDepthMeters == 0.0) return true;
        for (std::size_t band = 0; band < contact.bands.size(); ++band) {
            if (contact.bands[band].fractureAgeSeconds &&
                std::abs(stiffness * trialExtension(contact, band, stuckOffset)) > contact.loading.frictionLimitsPascals[band]) {
                return false;
            }
        }
        return true;
    })) return stuckOffset;

    // The support keeps the residual strictly decreasing even when every band slides.
    for (unsigned iteration = 0; iteration < 64; ++iteration) {
        const double middle = std::midpoint(lower, upper);
        const double residual = forceResidual(middle);
        if (residual == 0.0 || middle == lower || middle == upper) return middle;
        if (residual > 0.0) lower = middle;
        else upper = middle;
    }
    return std::midpoint(lower, upper);
}

[[nodiscard]] double elasticEnergy(const CoupledShearReading& state, double stiffness) noexcept {
    double energy = 0.5 * stiffness * supportDepth(state) * state.supportOffsetMeters * state.supportOffsetMeters;
    for (const auto& contact : state.contacts) {
        if (contact.loading.sharedSolidDepthMeters == 0.0) continue;
        for (std::size_t band = 0; band < contact.bands.size(); ++band) {
            const double extension = trialExtension(contact, band, state.supportOffsetMeters);
            energy += 0.25 * stiffness * contact.loading.sharedSolidDepthMeters * extension * extension;
        }
    }
    return energy;
}

[[nodiscard]] double relax(CoupledShearReading& state, double stiffness) noexcept {
    state.supportOffsetMeters = forceBalancedOffset(state, stiffness);
    double frictionHeat = 0.0;
    for (auto& contact : state.contacts) {
        const double depth = contact.loading.sharedSolidDepthMeters;
        for (std::size_t index = 0; index < contact.bands.size(); ++index) {
            auto& band = contact.bands[index];
            band.stressPascals = depth > 0.0 ? contactStress(contact, index, state.supportOffsetMeters, stiffness) : 0.0;
            if (depth == 0.0 || !band.fractureAgeSeconds) continue;
            const double extension = trialExtension(contact, index, state.supportOffsetMeters);
            const double trialStress = stiffness * extension;
            if (trialStress == band.stressPascals) continue;
            const double increment = (trialStress - band.stressPascals) / stiffness;
            band.slipMeters += increment;
            frictionHeat += 0.5 * depth * std::abs(increment * band.stressPascals);
        }
    }
    state.work.elasticEnergyJoulesPerMeter = elasticEnergy(state, stiffness);
    state.work.frictionHeatJoulesPerMeter += frictionHeat;
    return frictionHeat;
}

void fractureLoadedBands(CoupledShearReading& state, double stiffness, double separationWork, double fractureAge,
    bool holdPrimaryContact) noexcept {
    // At most four bands can fail. Try the primary contact first, shallow before deep,
    // and restart after every event with the newly balanced force on all bands.
    for (std::size_t event = 0; event < 4; ++event) {
        bool fractured = false;
        for (std::size_t index = holdPrimaryContact ? 1 : 0; index < state.contacts.size() && !fractured; ++index) {
            const auto& contact = state.contacts[index];
            const double cost = 0.5 * contact.loading.sharedSolidDepthMeters * separationWork;
            for (std::size_t band = 0; band < contact.bands.size(); ++band) {
                if (contact.bands[band].fractureAgeSeconds ||
                    std::abs(contact.bands[band].stressPascals) <= contact.loading.frictionLimitsPascals[band]) continue;
                auto candidate = state;
                auto& fracturedBand = candidate.contacts[index].bands[band];
                fracturedBand.fractureAgeSeconds = fractureAge;
                const double frictionHeat = relax(candidate, stiffness);
                const double available = (state.work.elasticEnergyJoulesPerMeter - candidate.work.elasticEnergyJoulesPerMeter) -
                    frictionHeat;
                if (available < cost) continue;
                fracturedBand.stressBeforeFracturePascals = contact.bands[band].stressPascals;
                fracturedBand.availableFractureWorkJoulesPerMeter = available;
                fracturedBand.requiredFractureWorkJoulesPerMeter = cost;
                candidate.work.fractureWorkJoulesPerMeter += cost;
                candidate.work.releasedMechanicalEnergyJoulesPerMeter += available - cost;
                if (band == 0) {
                    candidate.contacts[index].deeperStressChangeAtShallowFracturePascals =
                        candidate.contacts[index].bands[1].stressPascals - contact.bands[1].stressPascals;
                }
                if (index == 0 && !contact.bands.front().fractureAgeSeconds && !contact.bands.back().fractureAgeSeconds) {
                    candidate.neighborShallowStressChangeAtPrimaryFracturePascals =
                        candidate.contacts[1].bands.front().stressPascals - state.contacts[1].bands.front().stressPascals;
                }
                state = candidate;
                fractured = true;
                break;
            }
        }
        if (!fractured) break;
    }
}

} // namespace

CoupledShearReading advanceCoupledShear(CoupledShearReading state,
    const std::array<ShearContactLoading, 2>& loading, double stiffness, double separationWork,
    std::optional<double> fractureAge, bool holdPrimaryContact) noexcept {
    // Growing or eroding the engaged thickness changes its elastic energy even at fixed coordinates.
    for (std::size_t index = 0; index < loading.size(); ++index) {
        auto& current = state.contacts[index].loading;
        current.sharedSolidDepthMeters = loading[index].sharedSolidDepthMeters;
        current.directionFromSharedBank = loading[index].directionFromSharedBank;
        current.frictionLimitsPascals = loading[index].frictionLimitsPascals;
    }
    const double restrainedEnergy = elasticEnergy(state, stiffness);
    state.work.confinementWorkJoulesPerMeter += restrainedEnergy - state.work.elasticEnergyJoulesPerMeter;
    const double confinementHeat = relax(state, stiffness);
    const double restedEnergy = state.work.elasticEnergyJoulesPerMeter;
    state.work.releasedMechanicalEnergyJoulesPerMeter += std::max(0.0, restrainedEnergy - restedEnergy - confinementHeat);

    // Incremental displacement work equals the change in spring energy plus slip dissipation.
    for (std::size_t index = 0; index < loading.size(); ++index) {
        state.contacts[index].loading.imposedOffsetMeters = loading[index].imposedOffsetMeters;
    }
    const double drivingHeat = relax(state, stiffness);
    state.work.drivingWorkJoulesPerMeter += state.work.elasticEnergyJoulesPerMeter - restedEnergy + drivingHeat;
    if (fractureAge) fractureLoadedBands(state, stiffness, separationWork, *fractureAge, holdPrimaryContact);
    return state;
}

} // namespace derivean::simulation::shearFracture
