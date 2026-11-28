#include "chart.hpp"

#include "planet/constant/Scale.hpp"
#include "sphere/fn/SphereQuery.hpp"

#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <string>

namespace derivean {
namespace {

constexpr double MaxPosition = 1e12;
constexpr double MaxSpan = 64 * sim::PlanetSpan;
constexpr double MinSpan = 1.0;
constexpr int MaxSize = 1024;
constexpr std::array FloatRasters{"ground", "water", "discharge", "ice", "warmth", "cover"};
constexpr std::array ByteRasters{"bedrock", "waters", "level"};

double readNumber(Napi::Object input, const char* name, double min, double max) {
    const Napi::Value value = input.Get(name);
    if (!value.IsNumber()) throw Napi::TypeError::New(input.Env(), std::string("Chart request needs a numeric ") + name);
    const double number = value.As<Napi::Number>().DoubleValue();
    if (!std::isfinite(number) || number < min || number > max)
        throw Napi::RangeError::New(input.Env(), std::string("Chart request ") + name + " is out of range");
    return number;
}

void leave(ChartGate::Readers& readers) {
    std::lock_guard lock(readers.mutex);
    --readers.count;
    readers.idle.notify_all();
}

struct Leaving {
    std::shared_ptr<ChartGate::Readers> readers;
    ~Leaving() { leave(*readers); }
};

class ChartWork final : public Napi::AsyncWorker {
public:
    ChartWork(Napi::Env env, std::shared_ptr<const sim::SpherePlanet> planet, sim::TangentAnchor anchor, uint64_t epoch,
              double cx, double cz, double span, int size, std::shared_ptr<ChartGate::Readers> readers)
        : Napi::AsyncWorker(env), deferred_(Napi::Promise::Deferred::New(env)),
          planet_(std::move(planet)), anchor_(anchor), epoch_(epoch), cx_(cx), cz_(cz), span_(span), size_(size), readers_(std::move(readers)) {
        const size_t pixels = size_t(size_) * size_t(size_);
        auto buffer = Napi::ArrayBuffer::New(env, pixels * (FloatRasters.size() * sizeof(float) + ByteRasters.size()));
        auto output = Napi::Object::New(env);
        auto origin = Napi::Array::New(env, 2);
        origin[uint32_t(0)] = cx_ - 0.5 * span_;
        origin[uint32_t(1)] = cz_ - 0.5 * span_;
        output["origin"] = origin;
        output["pitch"] = span_ / size_;
        output["size"] = size_;
        size_t offset = 0;
        for (const char* name : FloatRasters) {
            output[name] = Napi::Float32Array::New(env, pixels, buffer, offset);
            offset += pixels * sizeof(float);
        }
        for (const char* name : ByteRasters) {
            output[name] = Napi::Uint8Array::New(env, pixels, buffer, offset);
            offset += pixels;
        }
        memory_ = static_cast<uint8_t*>(buffer.Data());
        output_ = Napi::Persistent(output);
        std::lock_guard lock(readers_->mutex);
        ++readers_->count;
    }

    ~ChartWork() override {
        if (readers_) leave(*readers_);
    }

    Napi::Promise promise() const { return deferred_.Promise(); }

protected:
    void Execute() override {
        const Leaving leaving{std::move(readers_)};
        const size_t pixels = size_t(size_) * size_t(size_);
        float* ground = reinterpret_cast<float*>(memory_);
        float* water = ground + pixels;
        float* discharge = water + pixels;
        float* ice = discharge + pixels;
        float* warmth = ice + pixels;
        float* cover = warmth + pixels;
        uint8_t* bedrock = reinterpret_cast<uint8_t*>(cover + pixels);
        uint8_t* waters = bedrock + pixels;
        uint8_t* level = waters + pixels;

        const double pitch = span_ / double(size_);
        // Match GameBridge chart detail bands honestly against requested pixel pitch (DREV-032).
        finest_ = pitch <= 1.0 ? 4 : pitch <= 16.0 ? 3 : pitch <= 256.0 ? 2 : pitch <= 4096.0 ? 1 : 0;
        const bool hasOcean = planet_->surfaceWater > 0.0;
        const double x0 = cx_ - 0.5 * span_, z0 = cz_ - 0.5 * span_;
        const float nan = std::numeric_limits<float>::quiet_NaN();
        int32_t hint = -1;
        for (int j = 0; j < size_; ++j) {
            const double lz = z0 + (j + 0.5) * pitch;
            for (int i = 0; i < size_; ++i) {
                const double lx = x0 + (i + 0.5) * pitch;
                const size_t at = size_t(j) * size_t(size_) + size_t(i);
                const sim::Vec3 u = sim::normalized(anchor_.up * anchor_.radius + anchor_.east * lx + anchor_.south * lz);
                const sim::SphereTerrainColumn col = sim::sampleSphereTerrain(*planet_, u, &hint);
                ground[at] = float(col.ground);
                const bool wet = hasOcean && col.oceanConnected && col.ground < col.seaLevel;
                water[at] = wet ? float(col.seaLevel) : nan;
                discharge[at] = 0.0f;
                ice[at] = col.surface == sim::Material::Ice ? 4.0f : 0.0f;
                warmth[at] = float(col.temperatureK - 273.15);
                cover[at] = float(col.cover);
                bedrock[at] = uint8_t(sim::sphereBedrockAt(*planet_, col, u));
                waters[at] = wet ? 1 : 0;
                level[at] = finest_;
            }
        }
    }

    void OnOK() override try {
        Napi::Object output = output_.Value();
        output["tiles"] = double(epoch_);
        output["finest"] = int(finest_);
        deferred_.Resolve(output);
    } catch (const Napi::Error&) {
    }

    void OnError(const Napi::Error& error) override try {
        deferred_.Reject(error.Value());
    } catch (const Napi::Error&) {
    }

private:
    Napi::Promise::Deferred deferred_;
    Napi::ObjectReference output_;
    std::shared_ptr<const sim::SpherePlanet> planet_;
    sim::TangentAnchor anchor_;
    uint64_t epoch_;
    double cx_, cz_, span_;
    int size_;
    uint8_t finest_{0};
    std::shared_ptr<ChartGate::Readers> readers_;
    uint8_t* memory_{};
};

} // namespace

ChartGate::ChartGate() : readers_(std::make_shared<Readers>()) {}
ChartGate::~ChartGate() { wait(); }

void ChartGate::wait() {
    std::unique_lock lock(readers_->mutex);
    readers_->idle.wait(lock, [&] { return readers_->count == 0; });
}

Napi::Value requestChart(const Napi::CallbackInfo& info, const Game& game, ChartGate& gate) try {
    const Napi::Env env = info.Env();
    if (!info[0].IsObject()) throw Napi::TypeError::New(env, "Missing chart request");
    const auto input = info[0].As<Napi::Object>();
    const double cx = readNumber(input, "x", -MaxPosition, MaxPosition);
    const double cz = readNumber(input, "z", -MaxPosition, MaxPosition);
    const double span = readNumber(input, "span", MinSpan, MaxSpan);
    const int size = int(std::floor(readNumber(input, "size", 1, MaxSize)));

    if (const Napi::Value unless = input.Get("unless");
        unless.IsNumber() && unless.As<Napi::Number>().DoubleValue() == double(game.anchorEpoch)) {
        auto same = Napi::Promise::Deferred::New(env);
        same.Resolve(env.Null());
        return same.Promise();
    }

    auto work = std::make_unique<ChartWork>(env, game.nature.planetSnapshot, game.anchor, game.anchorEpoch, cx, cz, span, size, gate.readers());
    const Napi::Promise promise = work->promise();
    work->Queue();
    work.release();
    return promise;
} catch (const Napi::Error&) {
    throw;
} catch (const std::exception& error) {
    throw Napi::Error::New(info.Env(), error.what());
}

} // namespace derivean
