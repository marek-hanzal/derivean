#pragma once

#include "planet-interval/schema/Revision.hpp"

namespace derivean::engine::planetRun {

template <class State> [[nodiscard]] planetInterval::Revision describeRevision(const State& snapshot) {
    if constexpr (requires { snapshot.sample->columns->revision; }) {
        return {snapshot.runIdentity, snapshot.sample->columns->revision, snapshot.sample->time};
    } else {
        return {snapshot.runIdentity, snapshot.sample->matter->fields->revision, snapshot.sample->time};
    }
}

} // namespace derivean::engine::planetRun
