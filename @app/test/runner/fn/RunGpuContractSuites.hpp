#pragma once

#include "runner/type/GpuContractContext.hpp"
#include "runner/type/GpuContractResults.hpp"
#include "runner/type/GpuContractSuite.hpp"
#include "runner/type/GpuRunnerOperations.hpp"

#include <span>

namespace derivean::application::test {

[[nodiscard]] std::span<const GpuContractSuite> productionGpuContractSuites() noexcept;

bool executeSelectedGpuContract(
    std::span<const GpuContractSuite> suiteTable,
    const char* selector,
    const GpuContractContext& context,
    const GpuRunnerOperations& operations = {}
);

GpuContractResults executeFullGpuContractSuites(
    std::span<const GpuContractSuite> suiteTable,
    const GpuContractContext& context,
    const GpuRunnerOperations& operations = {}
);

bool runSelectedGpuContract(const char* selector, const GpuContractContext& context);
GpuContractResults runFullGpuContracts(const GpuContractContext& context);
void printGpuContractSummary(const GpuContractResults& results);

} // namespace derivean::application::test
