#pragma once
#include <cstddef>

namespace derivean::world {
struct MatterRefinementWork {
    std::size_t parentsSplit{};
    std::size_t childrenValidated{};
    std::size_t indexReferencesBuilt{};
    std::size_t copiedFieldBytes{};
    std::size_t candidateFieldBytes{};
    std::size_t candidateIndexBytes{};
    std::size_t partitionChangeBytes{};
    // Peak owned refinement storage across assembly and indexing. Includes candidate storage,
    // children, temporary inventory, provenance and owner selection. Excludes the input view and computation scratch.
    std::size_t peakCandidateBytes{};
};
} // namespace derivean::world
