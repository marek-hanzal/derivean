#pragma once
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/fn/RestoredRunIdentity.hpp"
#include "planet-run/schema/RunStatus.hpp"

namespace derivean::engine::planetStorage {
template <class State>
[[nodiscard]] planetRun::CommandResult validateRestoredRun(const planetRun::RunStatus<State>& restored,
                                                           std::uint64_t firstAvailableIdentity) {
    if (!restored.origin || restored.origin->runIdentity == 0 || !restored.snapshot || !restored.snapshot->sample ||
        !restored.snapshot->sample->matter || !restored.snapshot->sample->matter->fields) {
        return std::unexpected("Restored planet is missing a committed sample or its origin");
    }

    const auto identity = planetRun::restoredRunIdentity(firstAvailableIdentity, restored.origin->runIdentity);
    if (!identity) {
        return std::unexpected(identity.error());
    }
    const auto& sample = *restored.snapshot->sample;
    const auto revision = sample.matter->fields->revision;
    if (restored.runIdentity != *identity || restored.snapshot->runIdentity != *identity || revision == 0 ||
        revision != restored.origin->revision || sample.time != restored.origin->time ||
        sample.time.stepCount != restored.configuration.stepCount ||
        !simulation::time::validateSampleTime(sample.time)) {
        return std::unexpected("Restored planet has an inconsistent identity, revision or exact clock");
    }
    return planetRun::checkConfiguration(restored.configuration);
}
} // namespace derivean::engine::planetStorage
