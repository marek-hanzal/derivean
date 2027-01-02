#pragma once

namespace derivean::engine::test {

[[nodiscard]] bool checkPlanetPersistence();

namespace detail {

[[nodiscard]] bool checkDeepTimeCheckpointRecorderDictionaryWorkflow();

} // namespace detail

} // namespace derivean::engine::test
