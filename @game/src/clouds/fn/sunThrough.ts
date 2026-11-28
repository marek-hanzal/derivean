import { ForwardShare, ForwardThinning, LeastThrough, ShadowDepthGain } from "../constant/shadow";

// Share of direct sunlight that comes out below cloud of optical depth `depth` along the beam: the straight beam dies
// off as Beer and Lambert say; light scattered forward keeps thin cloud bright, and a sliver emerges from the thickest.
export const sunThrough = (depth: number) => {
  const tau = depth * ShadowDepthGain;
  return LeastThrough + (1 - LeastThrough) * ((1 - ForwardShare) * Math.exp(-tau) + ForwardShare * Math.exp(-tau * ForwardThinning));
};
