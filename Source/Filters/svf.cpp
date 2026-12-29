#include <math.h>
#include "svf.h"
#include "dsp.h"

using namespace daisysp;

void Svf::Init(float sample_rate)
{
    sr_        = sample_rate;
    fc_        = 200.0f;
    res_       = 0.5f;
    drive_     = 0.5f;
    pre_drive_ = 0.5f;
    freq_      = 0.25f;
    damp_      = 0.0f;
    notch_     = 0.0f;
    low_       = 0.0f;
    high_      = 0.0f;
    band_      = 0.0f;
    peak_      = 0.0f;
    input_     = 0.0f;
    out_notch_ = 0.0f;
    out_low_   = 0.0f;
    out_high_  = 0.0f;
    out_peak_  = 0.0f;
    out_band_  = 0.0f;
    keep_      = Keep(freq_, damp_);
    fc_max_    = sr_ / 3.f;
    sr_recip_  = 1.f / sr_;
}

void Svf::Process(float in)
{
    float low = low_, band = band_, high1, high2;
    input_ = in;
    // two passes, the outputs are the average of both
    const float notch1 = in - damp_ * band;
    Pass(in, freq_, damp_, drive_, low, high1, band);
    const float low1 = low, band1 = band;
    const float notch2 = in - damp_ * band;
    Pass(in, freq_, damp_, drive_, low, high2, band);
    low_       = low;
    band_      = band;
    high_      = high2;
    notch_     = notch2;
    out_low_   = 0.5f * (low1 + low);
    out_high_  = 0.5f * (high1 + high2);
    out_band_  = 0.5f * (band1 + band);
    out_peak_  = out_low_ - out_high_;
    out_notch_ = 0.5f * (notch1 + notch2);
}

void Svf::SetFreq(float f)
{
    fc_   = fclamp(f, 1.0e-6, fc_max_);
    freq_ = Coefficient(fc_ * sr_recip_);
    damp_ = Damping(freq_, res_);
    keep_ = Keep(freq_, damp_);
}

void Svf::SetRes(float r)
{
    res_   = fclamp(r, 0.f, 1.f);
    damp_  = Damping(freq_, res_);
    keep_  = Keep(freq_, damp_);
    drive_ = pre_drive_ * res_;
}

void Svf::SetDrive(float d)
{
    float drv  = fclamp(d * 0.1f, 0.f, 1.f);
    pre_drive_ = drv;
    drive_     = pre_drive_ * res_;
}
