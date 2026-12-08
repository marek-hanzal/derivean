#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::replay_contract {

bool verifyReanchorPipelineRollback(const render::device::GraphicsDevice& graphicsDevice);

}
