#pragma once

#include "planet-persistence/service/ZstdDictionaryCodec.hpp"

#include <memory>

namespace derivean::engine::planetPersistence {

// Returns the process-wide cached domain-trained Zstandard dictionary (`ZSTD_CDict` + `ZSTD_DDict`) built
// deterministically from representative dirty-chunk surface delta and edit-ledger samples.
[[nodiscard]] std::shared_ptr<const ZstdDictionaryCodec> acquireSharedSurfaceDeltaZstdDictionary();

} // namespace derivean::engine::planetPersistence
