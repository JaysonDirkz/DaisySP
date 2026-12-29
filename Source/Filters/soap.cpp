#include "soap.h"
#include "Utility/dsp.h"
#include <cmath>


using namespace daisysp;

void Soap::Init(float sample_rate)
{
    soap_center_freq_ = 400.0;
    soap_bandwidth_   = 50.0;
    in_0_             = 0.0; // input            x0
    din_1_            = 0.0; // delayed input    x1
    din_2_            = 0.0; // delayed input    x2
    dout_1_           = 0.0; // delayed output   y1
    dout_2_           = 0.0; // delayed output   y2
    all_output_       = 0.0; // all pass output  y0
    out_bandpass_     = 0.0; // bandpass output
    out_bandreject_   = 0.0; // bandreject output
    sr_               = sample_rate;
    dirty_            = true;
    return;
}

void Soap::Process(float in)
{
    if(dirty_)
    {
        dirty_ = false;
        // all pass coefficients: d = -cos(2 pi f), c = (t - 1) / (t + 1), t = tan(pi bw)
        const float d  = -FastCosTurns(soap_center_freq_ / sr_);
        // (outside of this range the filter is unstable)
        const float bw = fclamp(soap_bandwidth_ / sr_, 0.0f, 0.499f);
        float       s, co;
        FastTanParts(bw, s, co);
        c_  = (s - co) / (s + co);
        dc_ = d - d * c_;
    }

    in_0_ = in;

    all_output_ = din_2_ - c_ * in_0_ + dc_ * (din_1_ - dout_1_) + c_ * dout_2_;

    // move samples in delay for next sample
    din_2_  = din_1_;
    din_1_  = in_0_;
    dout_2_ = dout_1_;
    dout_1_ = all_output_;

    // make factor -1.0 to create a bandpass
    out_bandpass_ = (in_0_ - all_output_) * 0.5f;

    // make factor +1.0 to create a bandreject
    out_bandreject_ = (in_0_ + all_output_ * 0.99f) * 0.5f;
}

void Soap::SetCenterFreq(float f)
{
    soap_center_freq_ = f;
    dirty_            = true;
}

void Soap::SetFilterBandwidth(float b)
{
    soap_bandwidth_ = b;
    dirty_          = true;
}
