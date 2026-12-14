#pragma once
#include "planet-run/schema/Revision.hpp"

namespace derivean::engine::planetRun {
template <class State> [[nodiscard]] Revision describeRevision(const State& snapshot) {
    return {snapshot.runIdentity, snapshot.sample->matter->fields->revision, snapshot.sample->time};
}
} // namespace derivean::engine::planetRun
