#pragma once
#include "Prediction.hpp"
#include "RadialCheck.hpp"
#include "work-queue/service/WorkQueue.hpp"

namespace derivean::engine::test::motionReference {
[[nodiscard]] std::vector<Prediction> predict(unsigned refinement, const Profile& reference, WorkQueue& workers);
} // namespace derivean::engine::test::motionReference
