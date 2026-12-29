#include <math.h>
#include "crossfade.h"
#include "dsp.h"


using namespace daisysp;

static constexpr float kCrossLogMin = -13.8155106f; // log(0.000001)
static constexpr float kCrossLogMax = 0.0f;

float CrossFade::Process(float &in1, float &in2)
{
    float scalar_1, scalar_2;
    switch(curve_)
    {
        case CROSSFADE_LIN:
            scalar_1 = pos_;
            return (in1 * (1.0f - scalar_1)) + (in2 * scalar_1);

        case CROSSFADE_CPOW:
            scalar_1 = FastSinTurns(pos_ * 0.25f);
            scalar_2 = FastSinTurns((1.0f - pos_) * 0.25f);
            return (in1 * scalar_2) + (in2 * scalar_1);

        case CROSSFADE_LOG:
            scalar_1
                = FastExp(pos_ * (kCrossLogMax - kCrossLogMin) + kCrossLogMin);
            return (in1 * (1.0f - scalar_1)) + (in2 * scalar_1);

        case CROSSFADE_EXP:
            scalar_1 = pos_ * pos_;
            return (in1 * (1.0f - scalar_1)) + (in2 * scalar_1);

        default: return 0;
    }
}
