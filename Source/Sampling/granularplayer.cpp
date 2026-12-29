#include "granularplayer.h"
#include "Utility/dsp.h"

using namespace daisysp;

void GranularPlayer::Init(float* sample, int size, float sample_rate)
{
    /*initialize variables to private members*/
    sample_      = sample;
    size_        = size;
    sample_rate_ = sample_rate;
    /*initialize phasors. phs2_ is initialized with a phase offset of 0.5f to create an overlapping effect*/
    phs_.Init(sample_rate_, 0, 0);
    phsImp_.Init(sample_rate_, 0, 0);
    phs2_.Init(sample_rate_, 0, 0.5f);
    phsImp2_.Init(sample_rate_, 0, 0);
    /*calculate sample frequency*/
    sample_frequency_ = sample_rate_ / size_;
    /*initialize half cosine envelope*/
    for(int i = 0; i < 256; i++)
    {
        cosEnv_[i] = sinf((i / 256.0f) * M_PI);
    }
}

uint32_t GranularPlayer::WrapIdx(uint32_t idx, uint32_t sz)
{
    /*wraps idx to sz*/
    return idx < sz ? idx : idx % sz;
}

float GranularPlayer::CentsToRatio(float cents)
{
    /*converts cents to  ratio*/
    return FastExp2(cents * (1.0f / 1200.0f));
}


float GranularPlayer::MsToSamps(float ms, float samplerate)
{
    /*converts milliseconds to  number of samples*/
    return (ms * 0.001f) * samplerate;
}

float GranularPlayer::NegativeInvert(Phasor* phs, float frequency)
{
    /*inverts the phase of the phasor if the frequency is negative, mimicking pure data's phasor~ object*/
    return (frequency > 0) ? phs->Process() : (1.0f - phs->Process());
}

float GranularPlayer::Process(float speed,
                              float transposition,
                              float grain_size)
{
    grain_size_    = grain_size;
    speed_         = speed * sample_frequency_;
    transposition_ = (CentsToRatio(transposition) - speed)
                     * (grain_size >= 1.0f ? 1000.0f / grain_size_ : 1.0f);
    phs_.SetFreq(fabsf((speed_ * 0.5f)));
    phs2_.SetFreq(fabsf((speed_ * 0.5f)));
    phsImp_.SetFreq(fabsf(transposition_));
    idxSpeed_   = NegativeInvert(&phs_, speed_) * size_;
    idxSpeed2_  = NegativeInvert(&phs2_, speed_) * size_;
    // The two transposition phasors start together and always get the same frequency.
    idxTransp_ = idxTransp2_ = NegativeInvert(&phsImp_, transposition_)
                               * MsToSamps(grain_size_, sample_rate_);
    idx_        = WrapIdx((uint32_t)(idxSpeed_ + idxTransp_), size_);
    idx2_       = WrapIdx((uint32_t)(idxSpeed2_ + idxTransp2_), size_);
    sig_        = sample_[idx_] * cosEnv_[(uint32_t)(phs_.Process() * 256) & 255];
    sig2_       = sample_[idx2_] * cosEnv_[(uint32_t)(phs2_.Process() * 256) & 255];
    return (sig_ + sig2_) * 0.5f;
}