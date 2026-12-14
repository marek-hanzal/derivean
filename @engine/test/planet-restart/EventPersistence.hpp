#pragma once
#include "calculation-samples/ShortEvent.hpp"
#include <filesystem>

namespace derivean::engine::test::planetRestart {
enum class EventGraph { fixedStep, returnEnergy };

void saveEvent(const std::filesystem::path& path, EventGraph graph, const samples::EventStore::Sample& sample);
samples::EventStore::Sample restoreEvent(const std::filesystem::path& path, EventGraph graph);
} // namespace derivean::engine::test::planetRestart
