/*
Comp Eng 3DY4 (Computer Systems Integration Project)

Department of Electrical and Computer Engineering
McMaster University
Ontario, Canada
*/

#ifndef DY4_FILTER_H
#define DY4_FILTER_H

// add headers as needed
#include <iostream>
#include <vector>

// declaration of a function prototypes
void impulseResponseLPF(float, float, unsigned short int, std::vector<float> &, int);
void convolveFIR(std::vector<float> &, const std::vector<float> &, const std::vector<float> &);
void fmDemodArcan(std::vector<float> &I, std::vector<float> &Q, float& I_state, float& Q_state, std::vector<float> &fm_Demod);
void blockconv_rs(std::vector<float> &yb,const std::vector<float> &xb, const std::vector<float> &h, std::vector<float> &state, int D, int U);
void fmPll(std::vector<float> &ncoOut,std::vector<float> pllIn, float freq, float Fs, float ncoScale, float phaseAdjust, float normBandwidth, float &integrator, float &phaseEstim, float &feedbackI, float &feedbackQ, float &ncoOutState, float &trigOffset);
void bandPassFilter(float fb, float fe, float Fs, unsigned short int num_taps, std::vector<float> &h);
void impulseResponseRootRaisedCosine(float Fs, int num_taps, std::vector<float>& impulseResponseRRC);
void diff_decode(std::vector<int> &input, std::vector<int> &decoded_output);
void manchester_decode(std::vector<int> &input, std::vector<int> &decoded_bits, int state);
void rds_signal_grab (std::vector<float> &input, std::vector<int> &output, int start_point,int sps);
void max_mogging_start_point(std::vector<float> &input, int sps, int &start_point);
void diff_decode(std::vector<int> &input, std::vector<int> &decoded_output, int &bitstate);
void Frame_Syncronization(std::vector<int> &inputBitStream, std::vector<int> &inputBitState, bool &sync);
std::string decodedMessage(std::vector<int> &bitmessage, char block_Type);
#endif // DY4_FILTER_H
