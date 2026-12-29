#include "autowah.h"
#include "Utility/dsp.h"
#include <math.h>

using namespace daisysp;


void Autowah::Init(float sample_rate)
{
    sampling_freq_ = sample_rate;
    const1_        = 1413.72f / sampling_freq_;
    const2_        = expf(0.0f - (100.0f / sampling_freq_));
    const4_        = expf(0.0f - (10.0f / sampling_freq_));

    wet_dry_ = 100.0f;
    level_   = 0.1f;
    wah_     = 0.0;


    peak_ = env_ = a1_ = a2_ = b0_ = y1_ = y2_ = 0.0f;


}

float Autowah::Process(float in)
{
    const float gain = 0.01f * (wet_dry_ * level_);
    const float dry  = (1.0f - 0.01f * wet_dry_) + (1.f - wah_);

    // envelope follower
    const float peak = fabsf(in);
    peak_            = fmax(peak, const4_ * peak_ + (1.0f - const4_) * peak);
    env_             = const2_ * env_ + (1.0f - const2_) * peak_;
    const float e    = fmin(1.0f, env_);

    // The three powers of two needed here share their factors:
    // 4^e, 2^(2.3 e) and 2^(2.3 e) / 2^(1 + 2 (1 - e)) = 2^(4.3 e - 3)
    const float p4   = FastExp2(2.0f * e);
    const float x    = 0.3f * e;
    const float p03  = 1.0f
                      + x
                            * (0.693147181f
                               + x
                                     * (0.240226507f
                                        + x
                                              * (0.0555041087f
                                                 + x
                                                       * (0.00961812911f
                                                          + x * 0.00133335581f))));
    const float p23  = p4 * p03;
    const float r    = 1.0f - const1_ * (0.125f * p23 * p4);

    // resonant filter, its coefficients follow the envelope slowly
    a1_ = 0.999f * a1_
          - 0.002f * (r * FastCosTurns(const1_ * 0.318309886f * p23));
    a2_ = 0.999f * a2_ + 0.001f * r * r;
    b0_ = 0.999f * b0_ + 0.0001f * p4;

    const float y = gain * b0_ * in - (a1_ * y1_ + a2_ * y2_);
    const float out = wah_ * (y - y1_) + dry * in;

    y2_ = y1_;
    y1_ = y;
    return out;
}
