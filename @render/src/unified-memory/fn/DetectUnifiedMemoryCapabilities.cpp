// Cohesion note (305 lines): single cross-platform hardware capability probe for Apple Silicon UMA (sysctl + Metal
// MTLDevice.hasUnifiedMemory) and Windows Resizable BAR (Direct3D 12 GPU Upload Heap / UMA + Vulkan DEVICE_LOCAL |
// HOST_VISIBLE heap > 256 MiB via dynamic library loading).
// Credits: Apple Inc. (Metal Best Practices Guide - Resource Storage Modes & Unified Memory Architecture),
// Microsoft (Direct3D 12 GPU Upload Heaps / Architecture1), Khronos Group (Vulkan Memory Properties), SDL3 GPU API
// (docs/credits.md).
#include "unified-memory/fn/DetectUnifiedMemoryCapabilities.hpp"

#include "unified-memory/constant/UnifiedMemoryConstants.hpp"

#include <cstddef>
#include <cstdint>
#include <string_view>

#if defined(__APPLE__)
#include <objc/message.h>
#include <objc/runtime.h>
#include <sys/sysctl.h>

extern "C" void* MTLCreateSystemDefaultDevice(void);
#elif defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <d3d12.h>
#include <dxgi1_4.h>
#include <windows.h>
#endif

namespace derivean::render::unifiedMemory {
namespace {

#if defined(__APPLE__)
[[nodiscard]] bool queryAppleSiliconArm64Sysctl() noexcept {
    std::int32_t arm64Flag = 0;
    std::size_t flagSizeBytes = sizeof(arm64Flag);
    if (sysctlbyname("hw.optional.arm64", &arm64Flag, &flagSizeBytes, nullptr, 0U) == 0 && arm64Flag != 0) {
        return true;
    }
#if defined(__aarch64__)
    return true;
#else
    return false;
#endif
}

void probeAppleMetalUnifiedMemory(UnifiedMemoryCapabilities& capabilitiesInOut) noexcept {
    capabilitiesInOut.appleSiliconArm64 = queryAppleSiliconArm64Sysctl();
    void* const rawMetalDevice = MTLCreateSystemDefaultDevice();
    if (rawMetalDevice == nullptr) {
        return;
    }
    auto* const metalDeviceObject = static_cast<id>(rawMetalDevice);
    using BooleanGetter = bool (*)(id, SEL);
    using UnsignedIntegerGetter = std::uint64_t (*)(id, SEL);
    using ReleaseSelector = void (*)(id, SEL);

    const bool hasUnifiedMemory =
        reinterpret_cast<BooleanGetter>(objc_msgSend)(metalDeviceObject, sel_registerName("hasUnifiedMemory"));
    const std::uint64_t recommendedWorkingSetBytes = reinterpret_cast<UnsignedIntegerGetter>(objc_msgSend)(
        metalDeviceObject, sel_registerName("recommendedMaxWorkingSetSize"));
    reinterpret_cast<ReleaseSelector>(objc_msgSend)(metalDeviceObject, sel_registerName("release"));

    capabilitiesInOut.metalUnifiedMemoryReported = hasUnifiedMemory;
    capabilitiesInOut.recommendedWorkingSetBytes = recommendedWorkingSetBytes;
    if (hasUnifiedMemory) {
        capabilitiesInOut.architectureKind = UnifiedMemoryArchitectureKind::AppleSiliconUnifiedMemory;
        capabilitiesInOut.hardwareSupportsUnifiedMemory = true;
        capabilitiesInOut.hostVisibleDeviceLocalHeapBytes = recommendedWorkingSetBytes;
        capabilitiesInOut.persistentRingSupported = true;
    }
}
#endif

#if defined(_WIN32)
void probeWindowsDirect3D12UnifiedOrResizableBar(UnifiedMemoryCapabilities& capabilitiesInOut) noexcept {
    HMODULE dxgiModule = LoadLibraryW(L"dxgi.dll");
    HMODULE d3d12Module = LoadLibraryW(L"d3d12.dll");
    if (dxgiModule == nullptr || d3d12Module == nullptr) {
        if (dxgiModule != nullptr) {
            FreeLibrary(dxgiModule);
        }
        if (d3d12Module != nullptr) {
            FreeLibrary(d3d12Module);
        }
        return;
    }

    using CreateDxgiFactory1Function = HRESULT(WINAPI*)(REFIID, void**);
    using D3D12CreateDeviceFunction = HRESULT(WINAPI*)(IUnknown*, D3D_FEATURE_LEVEL, REFIID, void**);
    const auto createDxgiFactory1 =
        reinterpret_cast<CreateDxgiFactory1Function>(GetProcAddress(dxgiModule, "CreateDXGIFactory1"));
    const auto createD3D12Device =
        reinterpret_cast<D3D12CreateDeviceFunction>(GetProcAddress(d3d12Module, "D3D12CreateDevice"));

    IDXGIFactory4* dxgiFactory = nullptr;
    if (createDxgiFactory1 != nullptr && createD3D12Device != nullptr &&
        SUCCEEDED(createDxgiFactory1(IID_PPV_ARGS(&dxgiFactory))) && dxgiFactory != nullptr) {
        IDXGIAdapter1* candidateAdapter = nullptr;
        for (UINT adapterIndex = 0U;
             dxgiFactory->EnumAdapters1(adapterIndex, &candidateAdapter) != DXGI_ERROR_NOT_FOUND; ++adapterIndex) {
            DXGI_ADAPTER_DESC1 adapterDescription{};
            if (SUCCEEDED(candidateAdapter->GetDesc1(&adapterDescription)) &&
                (adapterDescription.Flags & DXGI_ADAPTER_FLAG_SOFTWARE) == 0U) {
                ID3D12Device* probeDevice = nullptr;
                if (SUCCEEDED(
                        createD3D12Device(candidateAdapter, D3D_FEATURE_LEVEL_11_0, IID_PPV_ARGS(&probeDevice))) &&
                    probeDevice != nullptr) {
                    D3D12_FEATURE_DATA_ARCHITECTURE1 architectureData{};
                    const bool architectureOk = SUCCEEDED(probeDevice->CheckFeatureSupport(
                        D3D12_FEATURE_ARCHITECTURE1, &architectureData, sizeof(architectureData)));
                    bool gpuUploadHeapSupported = false;
#if defined(D3D12_FEATURE_D3D12_OPTIONS16)
                    D3D12_FEATURE_DATA_D3D12_OPTIONS16 options16Data{};
                    if (SUCCEEDED(probeDevice->CheckFeatureSupport(D3D12_FEATURE_D3D12_OPTIONS16, &options16Data,
                                                                   sizeof(options16Data)))) {
                        gpuUploadHeapSupported = (options16Data.GPUUploadHeapSupported != FALSE);
                    }
#endif
                    capabilitiesInOut.recommendedWorkingSetBytes =
                        static_cast<std::uint64_t>(adapterDescription.DedicatedVideoMemory) +
                        static_cast<std::uint64_t>(adapterDescription.SharedSystemMemory);
                    capabilitiesInOut.direct3D12GpuUploadHeapReported = gpuUploadHeapSupported;
                    if (architectureOk && architectureData.UMA != FALSE) {
                        capabilitiesInOut.architectureKind =
                            UnifiedMemoryArchitectureKind::WindowsDirect3D12UnifiedMemory;
                        capabilitiesInOut.hardwareSupportsUnifiedMemory = true;
                        capabilitiesInOut.hostVisibleDeviceLocalHeapBytes =
                            static_cast<std::uint64_t>(adapterDescription.SharedSystemMemory);
                        capabilitiesInOut.persistentRingSupported = true;
                    } else if (gpuUploadHeapSupported &&
                               static_cast<std::uint64_t>(adapterDescription.DedicatedVideoMemory) >
                                   unifiedMemoryResizableBarMinimumHeapBytes) {
                        capabilitiesInOut.architectureKind =
                            UnifiedMemoryArchitectureKind::WindowsResizableBarDeviceLocalHostVisible;
                        capabilitiesInOut.hardwareSupportsUnifiedMemory = true;
                        capabilitiesInOut.windowsResizableBarReported = true;
                        capabilitiesInOut.hostVisibleDeviceLocalHeapBytes =
                            static_cast<std::uint64_t>(adapterDescription.DedicatedVideoMemory);
                        capabilitiesInOut.persistentRingSupported = true;
                    }
                    probeDevice->Release();
                    candidateAdapter->Release();
                    break;
                }
            }
            candidateAdapter->Release();
            candidateAdapter = nullptr;
        }
        dxgiFactory->Release();
    }
    FreeLibrary(d3d12Module);
    FreeLibrary(dxgiModule);
}

void probeWindowsVulkanResizableBar(UnifiedMemoryCapabilities& capabilitiesInOut) noexcept {
    HMODULE vulkanModule = LoadLibraryW(L"vulkan-1.dll");
    if (vulkanModule == nullptr) {
        return;
    }

    struct VulkanApplicationInfo {
        std::uint32_t structureType;
        const void* nextPointer;
        const char* applicationName;
        std::uint32_t applicationVersion;
        const char* engineName;
        std::uint32_t engineVersion;
        std::uint32_t apiVersion;
    };

    struct VulkanInstanceCreateInfo {
        std::uint32_t structureType;
        const void* nextPointer;
        std::uint32_t flags;
        const VulkanApplicationInfo* applicationInfo;
        std::uint32_t enabledLayerCount;
        const char* const* enabledLayerNames;
        std::uint32_t enabledExtensionCount;
        const char* const* enabledExtensionNames;
    };

    struct VulkanMemoryType {
        std::uint32_t propertyFlags;
        std::uint32_t heapIndex;
    };

    struct VulkanMemoryHeap {
        std::uint64_t sizeBytes;
        std::uint32_t flags;
    };

    struct VulkanPhysicalDeviceMemoryProperties {
        std::uint32_t memoryTypeCount;
        VulkanMemoryType memoryTypes[32];
        std::uint32_t memoryHeapCount;
        VulkanMemoryHeap memoryHeaps[16];
    };

    using CreateInstanceFunction = std::int32_t(WINAPI*)(const VulkanInstanceCreateInfo*, const void*, void**);
    using DestroyInstanceFunction = void(WINAPI*)(void*, const void*);
    using EnumerateDevicesFunction = std::int32_t(WINAPI*)(void*, std::uint32_t*, void**);
    using GetMemoryPropertiesFunction = void(WINAPI*)(void*, VulkanPhysicalDeviceMemoryProperties*);

    const auto createInstance =
        reinterpret_cast<CreateInstanceFunction>(GetProcAddress(vulkanModule, "vkCreateInstance"));
    const auto destroyInstance =
        reinterpret_cast<DestroyInstanceFunction>(GetProcAddress(vulkanModule, "vkDestroyInstance"));
    const auto enumerateDevices =
        reinterpret_cast<EnumerateDevicesFunction>(GetProcAddress(vulkanModule, "vkEnumeratePhysicalDevices"));
    const auto getMemoryProperties = reinterpret_cast<GetMemoryPropertiesFunction>(
        GetProcAddress(vulkanModule, "vkGetPhysicalDeviceMemoryProperties"));

    if (createInstance != nullptr && destroyInstance != nullptr && enumerateDevices != nullptr &&
        getMemoryProperties != nullptr) {
        const VulkanApplicationInfo applicationInfo{0U, nullptr, "DeRivean", 1U, "DeRivean", 1U, (1U << 22U)};
        const VulkanInstanceCreateInfo instanceInfo{1U, nullptr, 0U, &applicationInfo, 0U, nullptr, 0U, nullptr};
        void* vulkanInstance = nullptr;
        if (createInstance(&instanceInfo, nullptr, &vulkanInstance) == 0 && vulkanInstance != nullptr) {
            std::uint32_t deviceCount = 0U;
            if (enumerateDevices(vulkanInstance, &deviceCount, nullptr) == 0 && deviceCount > 0U) {
                void* physicalDevices[8]{};
                std::uint32_t boundedCount = deviceCount > 8U ? 8U : deviceCount;
                if (enumerateDevices(vulkanInstance, &boundedCount, physicalDevices) == 0) {
                    constexpr std::uint32_t deviceLocalAndHostVisibleMask = (1U << 0U) | (1U << 1U);
                    std::uint64_t largestSharedHeapBytes = 0ULL;
                    for (std::uint32_t deviceIndex = 0U; deviceIndex < boundedCount; ++deviceIndex) {
                        VulkanPhysicalDeviceMemoryProperties memoryProperties{};
                        getMemoryProperties(physicalDevices[deviceIndex], &memoryProperties);
                        for (std::uint32_t typeIndex = 0U;
                             typeIndex < memoryProperties.memoryTypeCount && typeIndex < 32U; ++typeIndex) {
                            const VulkanMemoryType& memoryType = memoryProperties.memoryTypes[typeIndex];
                            if ((memoryType.propertyFlags & deviceLocalAndHostVisibleMask) ==
                                    deviceLocalAndHostVisibleMask &&
                                memoryType.heapIndex < memoryProperties.memoryHeapCount && memoryType.heapIndex < 16U) {
                                const std::uint64_t heapBytes =
                                    memoryProperties.memoryHeaps[memoryType.heapIndex].sizeBytes;
                                if (heapBytes > largestSharedHeapBytes) {
                                    largestSharedHeapBytes = heapBytes;
                                }
                            }
                        }
                    }
                    capabilitiesInOut.hostVisibleDeviceLocalHeapBytes = largestSharedHeapBytes;
                    capabilitiesInOut.recommendedWorkingSetBytes = largestSharedHeapBytes;
                    if (largestSharedHeapBytes > unifiedMemoryResizableBarMinimumHeapBytes) {
                        capabilitiesInOut.architectureKind =
                            UnifiedMemoryArchitectureKind::WindowsResizableBarDeviceLocalHostVisible;
                        capabilitiesInOut.hardwareSupportsUnifiedMemory = true;
                        capabilitiesInOut.windowsResizableBarReported = true;
                        capabilitiesInOut.vulkanDeviceLocalHostVisibleReported = true;
                        capabilitiesInOut.persistentRingSupported = true;
                    }
                }
            }
            destroyInstance(vulkanInstance, nullptr);
        }
    }
    FreeLibrary(vulkanModule);
}
#endif

} // namespace

UnifiedMemoryCapabilities detectUnifiedMemoryCapabilities(SDL_GPUDevice* gpuDevice) noexcept {
    UnifiedMemoryCapabilities capabilities{};
    if (gpuDevice == nullptr) {
        return capabilities;
    }
    const char* const rawDriverName = SDL_GetGPUDeviceDriver(gpuDevice);
    const std::string_view driverName = rawDriverName != nullptr ? std::string_view{rawDriverName} : std::string_view{};
#if defined(__APPLE__)
    if (driverName == "metal") {
        probeAppleMetalUnifiedMemory(capabilities);
    }
#elif defined(_WIN32)
    if (driverName == "vulkan") {
        probeWindowsVulkanResizableBar(capabilities);
    } else if (driverName == "direct3d12") {
        probeWindowsDirect3D12UnifiedOrResizableBar(capabilities);
    }
#else
    static_cast<void>(driverName);
#endif
    return capabilities;
}

const char* describeUnifiedMemoryArchitecture(UnifiedMemoryArchitectureKind architectureKind) noexcept {
    switch (architectureKind) {
    case UnifiedMemoryArchitectureKind::AppleSiliconUnifiedMemory:
        return "apple-silicon-metal-uma-shared";
    case UnifiedMemoryArchitectureKind::WindowsResizableBarDeviceLocalHostVisible:
        return "windows-resizable-bar-device-local-host-visible";
    case UnifiedMemoryArchitectureKind::WindowsDirect3D12UnifiedMemory:
        return "windows-direct3d12-uma";
    case UnifiedMemoryArchitectureKind::DiscreteStagedOnly:
    default:
        return "discrete-staged-copy-fallback";
    }
}

} // namespace derivean::render::unifiedMemory
