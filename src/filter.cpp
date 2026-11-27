/*
Comp Eng 3DY4 (Computer Systems Integration Project)

Department of Electrical and Computer Engineering
McMaster University
Ontario, Canada
*/

#include "dy4.h"
#include "filter.h"
#include <cmath>
#include <string>

// function to compute the impulse response "h" based on the sinc function
int parity_Matrix[26][10] = {{1,0,0,0,0,0,0,0,0,0}, \
    {0,1,0,0,0,0,0,0,0,0}, \
    {0,0,1,0,0,0,0,0,0,0}, \
    {0,0,0,1,0,0,0,0,0,0}, \
    {0,0,0,0,1,0,0,0,0,0}, \
    {0,0,0,0,0,1,0,0,0,0}, \
    {0,0,0,0,0,0,1,0,0,0}, \
    {0,0,0,0,0,0,0,1,0,0}, \
    {0,0,0,0,0,0,0,0,1,0}, \
    {0,0,0,0,0,0,0,0,0,1}, \
    {1,0,1,1,0,1,1,1,0,0}, \
    {0,1,0,1,1,0,1,1,1,0}, \
    {0,0,1,0,1,1,0,1,1,1}, \
    {1,0,1,0,0,0,0,1,1,1}, \
    {1,1,1,0,0,1,1,1,1,1}, \
    {1,1,0,0,0,1,0,0,1,1}, \
    {1,1,0,1,0,1,0,1,0,1}, \
    {1,1,0,1,1,1,0,1,1,0}, \
    {0,1,1,0,1,1,1,0,1,1}, \
    {1,0,0,0,0,0,0,0,0,1}, \
    {1,1,1,1,0,1,1,1,0,0}, \
    {0,1,1,1,1,0,1,1,1,0}, \
    {0,0,1,1,1,1,0,1,1,1}, \
    {1,0,1,0,1,0,0,1,1,1}, \
    {1,1,1,0,0,0,1,1,1,1}, \
    {1,1,0,0,0,1,1,0,1,1}};

void impulseResponseLPF(float Fs, float Fc, unsigned short int num_taps, std::vector<float> &h, int gain)
{
	// allocate memory for the impulse response
	h.clear(); h.resize(num_taps, 0.0);
	// the rest of the code in this function is to be completed by you
	// based on your understanding and the Python code from the first lab
	float Norm_cutoff = Fc/(Fs/2.0);

	for(int i=0; i< num_taps;i++){
		if(i == (num_taps-1)/2){
			h[i] = Norm_cutoff;
		}
		else{
			h[i] = Norm_cutoff*std::sin(PI*Norm_cutoff*(i-(num_taps-1)/2.0))/(PI*Norm_cutoff*(i-(num_taps-1)/2.0));
		}
		h[i] *= std::sin(i*PI/num_taps) * std::sin(i*PI/num_taps);
		h[i] *= gain;
	}

}

void bandPassFilter(float fb, float fe, float Fs, unsigned short int num_taps, std::vector<float> &h) {
    // allocate memory for the impulse response
	h.clear(); h.resize(num_taps, 0.0);

    float norm_center = float( ((fe+fb)/2.0) / (Fs/2.0) );
    float norm_pass = float( (fe-fb) / (Fs/2.0) );

    for (int i=0; i < (num_taps); i++) {
        // avoid division by zero in sinc for the center tap when num_taps is odd
        if (i == ( (num_taps-1)/2) ) {
            h[i] = norm_pass;
        }
        else {
            h[i] = norm_pass*( (std::sin( PI*( (norm_pass/2.0) * (i-(num_taps-1)/2.0) ) )) / (PI*((norm_pass/2.0) * (i - ((num_taps-1)/2.0)))) );
			//float sinc_arg = PI * (i - (num_taps - 1) / 2.0) * norm_pass;
            //h[i] = norm_pass * (std::sin(sinc_arg) / sinc_arg);
	    }
        
        h[i] = h[i]*(std::cos((i - (num_taps-1)/2)*PI*norm_center));
        // using identify sin^2(x) = (1 - cos(2x) ) / 2
        h[i] = h[i]*( (1 - (std::cos(2*( ((i*PI)/num_taps) ) ) )) / 2.0 );

    }

}

void fmPll (std::vector<float> &ncoOut,std::vector<float> pllIn, float freq, float Fs, float ncoScale, float phaseAdjust, float normBandwidth, float &integrator, float &phaseEstim, float &feedbackI, float &feedbackQ, float &ncoOutState, float &trigOffset){
	float Cp = 2.666;
	float Ci = 3.555;

	float Kp = (normBandwidth)*Cp;

	float Ki = (normBandwidth*normBandwidth)*Ci;
	
	//float ncoOut = np.empty(len(pllIn)+1);
	ncoOut.resize(pllIn.size(),0.0);
	//integrator = 0.0
	//phaseEst = 0.0
	//feedbackI = 1.0
	//feedbackQ = 0.0
	ncoOut[0] = ncoOutState;
	//trigOffset = 0
	float errorI;
	float errorQ;
	float errorD;
	float trigArg;

	for (int k=0; k< pllIn.size();k++){
		
		errorI = pllIn[k] * (feedbackI);
		errorQ = pllIn[k] * (-1.0*feedbackQ);  

		errorD = std::atan2(errorQ, errorI);

		integrator = integrator + Ki*errorD;

		phaseEstim = phaseEstim + Kp*errorD + integrator;
	
		trigOffset += 1.0;
		trigArg = 2*PI*(freq/Fs)*(trigOffset) + phaseEstim;
		feedbackI = std::cos(trigArg);
		feedbackQ = std::sin(trigArg);
		if(k < pllIn.size()-1){
			ncoOut[k+1] = std::cos(trigArg*ncoScale + phaseAdjust);	
		}else{
			ncoOutState = std::cos(trigArg*ncoScale + phaseAdjust);
		}
		
	}
}

// function to compute the filtered output "y" by doing the convolution with blocks
// of the input data "x" with the impulse response "h"
void blockconv_rs(std::vector<float> &yb,const std::vector<float> &xb, const std::vector<float> &h, std::vector<float> &state, int D, int U){

	yb.clear(); yb.resize(xb.size()*U/D, 0.0);
    for (int n = 0; n < yb.size(); n++) {
        for (int k = (n*D)%U; k < h.size(); k+=U){
            if ((n*D - k)/U >= 0) {
                yb[n] +=  h[k] * xb[(n*D - k)/U];
            } else {
                yb[n] += h[k] * state[state.size() + (n*D - k)/U] ;
            }
        }
    }
	for(int i=0; i<state.size();i++){
		state[i] = xb[i + xb.size() - h.size()];
	}
	
}

void fmDemodArcan(std::vector<float> &I, std::vector<float> &Q, float& I_state, float& Q_state, std::vector<float> &fm_Demod){
	
	fm_Demod.clear(); fm_Demod.resize(I.size());
	for(int k=0; k<I.size();k++){
		if(I[k] == 0.0 && Q[k] == 0.0){
			fm_Demod[k] = 0.0;
			
		}
		else{
			fm_Demod[k] = (I[k]*(Q[k]-Q_state)-Q[k]*(I[k]-I_state))/(I[k]*I[k]+Q[k]*Q[k]);
			
		}
		I_state = I[k];
		Q_state = Q[k];
			
	}
	
}

void impulseResponseRootRaisedCosine(float Fs, int num_taps, std::vector<float>& impulseResponseRRC){   
/*
        Root raised cosine (RRC) filter
    Fs      sampling rate at the output of the resampler in the RDS path
                sampling rate must be an integer multipler of 2375
                this integer multiple is the number of samples per symbol
N_taps      number of filter taps
*/
        // duration for each symbol - should NOT be changed for RDS!
	float T_symbol = 1.0/2375.0;

        // roll-off factor (must be greater than 0 and smaller than 1)
        // for RDS a value in the range of 0.9 is a good trade-off between
        // the excess bandwidth and the size/duration of ripples in the time-domain
	float beta = 0.90;

       // the RRC inpulse response that will be computed in this function
        //impulseResponseRRC = np.empty(N_taps)	
	impulseResponseRRC.clear();
    impulseResponseRRC.resize(num_taps, 0.0);

    for(int k = 0; k<num_taps; k++){
		float t = (k-num_taps/2.0)/Fs;
		// we ignore the 1/T_symbol scale factor
		if(t == 0.0){
			impulseResponseRRC[k] = 1.0 + beta*((4.0/PI)-1); //maybe call it PI idk
		}
		else if (t == -1*T_symbol/(4*beta) || t == T_symbol/(4.0*beta)){
			impulseResponseRRC[k] = (beta/std::sqrt(2.0))*(((1.0+2.0/PI)* (std::sin(PI/(4.0*beta)))) + ((1.0-2.0/PI)*(std::cos(PI/(4.0*beta)))));
		}
		else{ 
			impulseResponseRRC[k] = (std::sin(PI*t*(1.0-beta)/T_symbol) +  4.0*beta*(t/T_symbol)*std::cos(PI*t*(1.0+beta)/T_symbol))/(PI*t*(1.0-(4.0*beta*t/T_symbol)*(4.0*beta*t/T_symbol))/T_symbol);	
		}
	}
}

void max_mogging_start_point(std::vector<float> &input, int sps, int &start_point){

	//goes through all possible starting points with sps increments and checks which set returns greatest absolute
	// value distance from y=0 to dtermine an opyimal starting point to sample for highs and lows
	
	std::vector<float> avg_offline_list;
	avg_offline_list.resize(sps, 0.0);
	float avg_offline;
	int count;
	for(int i=0; i < sps;i++){
		avg_offline = 0.0;
		count = 0;
		for(int j = i; j<input.size(); j+= sps){
			avg_offline += input[j];
			count++;
		}
		avg_offline_list[i] = avg_offline/count;	
	}
	float max_offline = avg_offline_list[0];
	for(int x= 0; x<avg_offline_list.size(); x++){
		if(avg_offline_list[x]> max_offline){
			max_offline = avg_offline_list[x];
			start_point = x;
		}
	}
}

void rds_signal_grab (std::vector<float> &input, std::vector<int> &output, int start_point,int sps){
	
	//output.resize(std::ceil((input.size()-start_point)/sps), 0);
	output.clear();
	for (int i = start_point; i<input.size(); i+= sps){
		if(input[i] < 0.0) output.push_back(0);
		else output.push_back(1);
	}
}

void manchester_decode(std::vector<int> &input, std::vector<int> &decoded_bits, int state){

//might need to save a state of the last bit if input size is uneven number
	
	if(state != 2){
		input.push_back( state);
	}
	decoded_bits.resize(input.size()/2, 0);
	for(int i = 0; i < input.size()-1; i+= 2) {
		// L to H (LH)
		if (input[i] == 0 /* && input[i+1] == 1*/) {
			decoded_bits[i] = 0;
		}
		// H to L (HL)
		else if (input[i] == 1  /* && input[i+1] == 0*/) {
			decoded_bits[i] = 1;
		}
	}
	if(input.size() %2 != 0){
		state = input[input.size()-1];
	}
	else{
		state = 2;
	}

}

void diff_decode(std::vector<int> &input, std::vector<int> &decoded_output, int &bitstate){
	
	decoded_output.resize(input.size(),0);
	decoded_output.push_back((bitstate ^ input[0]));
	
	for(int i = 1; i<input.size(); i++){
		if(input[i] == input[i-1]) decoded_output[i] = 0;  //logical XOR
		else decoded_output[i] = 1;
	}
	bitstate = input[input.size() - 1];
}

void Frame_Syncronization(std::vector<int> &inputBitStream, std::vector<int> &inputBitState, bool &sync){

	
    inputBitStream.insert(inputBitStream.begin(), inputBitState.begin(), inputBitState.end());
    
	int index = 0;
	char blockType; 
	std::vector<int> checkword;
	std::vector<int> Message;
	while(index+26 < inputBitStream.size()){
		blockType = '\0';
		checkword.resize(10,0);
		for(int i = 0;i<10;i++){
			for(int j=0; j+index<index+26; j++ ){
				checkword[i] = checkword[i] ^ (parity_Matrix[j][i] * inputBitStream[j]);
			}
		}
		if (checkword == std::vector<int>{1,1,1,1,0,1,1,0,0,0}){
			blockType = 'A';
		} else if (checkword == std::vector<int>{1,1,1,1,0,1,0,1,0,0}){
			blockType = 'B';
		} else if (checkword == std::vector<int>{1,0,0,1,0,1,1,1,0,0}){
			blockType = 'C';
		} else if (checkword == std::vector<int>{1,1,1,1,0,0,1,1,0,0}){
			blockType = 'p';
		} else if (checkword == std::vector<int>{1,0,0,1,0,1,1,0,0,0}){
			blockType = 'D';
		}

		if(blockType == 'A' ){
			Message.clear(); 
			Message.insert(Message.end(), inputBitStream.begin() + index, inputBitStream.begin() + index + 16);
			std::cerr << decodedMessage(Message, blockType) << std::endl;
			index += 26;
			sync = true;
		}
		else if(blockType == 'B'){
			Message.clear(); 
			Message.insert(Message.end(), inputBitStream.begin() + index, inputBitStream.begin() + index + 16);
			std::cerr << decodedMessage(Message, blockType) << std::endl;
			index += 26;
			sync = true;
		}
		else if(blockType == 'D'){
			std::cerr << "Program Service: " << std::endl;
			sync = true;
		}

		else if(blockType == 'C' || blockType == 'p'){
			index += 26;
			sync = true;
		}
		else{
			index+= 1;
			
		}
	}
	inputBitState.clear();
	for (int i = index; i < inputBitStream.size(); i++){
		inputBitState.push_back(inputBitStream[i]);
	}
}
std::string decodedMessage(std::vector<int> &bitmessage, char block_Type){
	std::string output = "";
	std::string myString;
	if(block_Type == 'A'){
		output += "PI Code: ";
		for(int i=0;i<bitmessage.size();i+= 4){
			myString = std::to_string(bitmessage[i]) + std::to_string(bitmessage[i+1]) + std::to_string(bitmessage[i+2]) + std::to_string(bitmessage[i+3]);
			if(myString == "0000"){
				output += "0";
			}
			else if(myString == "0001"){
				output += "1";
			}
			else if(myString == "0010"){
				output += "2";
			}
			else if(myString == "0011"){
				output += "3";
			}
			else if(myString == "0100"){
				output += "4";
			}
			else if(myString == "0101"){
				output += "5";
			}
			else if(myString == "0110"){
				output += "6";
			}
			else if(myString == "0111"){
				output += "7";
			}
			else if(myString == "1000"){
				output += "8";
			}
			else if(myString == "1001"){
				output += "9";
			}
			else if(myString == "1010"){
				output += "a";
			}
			else if(myString == "1011"){
				output += "b";
			}
			else if(myString == "1100"){
				output += "c";
			}
			else if(myString == "1101"){
				output += "d";
			}
			else if(myString == "1110"){
				output += "e";
			}
			else if(myString == "1111"){
				output += "f";
			}
		
		}
	}
	else if(block_Type == 'B'){
		output += "Program Type: ";
		myString = std::to_string(bitmessage[6]) + std::to_string(bitmessage[7]) + std::to_string(bitmessage[8]) + std::to_string(bitmessage[9]) + std::to_string(bitmessage[10]);
		if(myString == "00000"){
			output += "Undefined";
		}
		else if(myString == "00001"){
			output += "News";
		}
		else if(myString == "00010"){
			output += "Information";
		}
		else if(myString == "00011"){
			output += "Sports";
		}
		else if(myString == "00100"){
			output += "Talk";
		}
		else if(myString == "00101"){
			output += "Rock";
		}
		else if(myString == "00110"){
			output += "Classic Rock";
		}
		else if(myString == "00111"){
			output += "Adult Hits";
		}
		else if(myString == "01000"){
			output += "Soft Rock";
		}
		else if(myString == "01001"){
			output += "Top 40";
		}
		else if(myString == "01010"){
			output += "Country";
		}
		else if(myString == "01011"){
			output += "Oldies";
		}
		else if(myString == "01100"){
			output += "Soft";
		}
		else if(myString == "01101"){
			output += "Nostalgia";
		}
		else if(myString == "01110"){
			output += "Jazz";
		}
		else if(myString == "01111"){
			output += "Classical";
		}
		else if(myString == "10000"){
			output += "Rhythm & Blues";
		}
		else if(myString == "10001"){
			output += "Soft Rhythm & Blues";
		}
		else if(myString == "10010"){
			output += "Foreign Language";
		}
		else if(myString == "10011"){
			output += "Religious Music";
		}
		else if(myString == "10100"){
			output += "Religious Talk";
		}
		else if(myString == "10101"){
			output += "Personality";
		}
		else if(myString == "10110"){
			output += "Public";
		}
		else if(myString == "10111"){
			output += "College";
		}
		else if(myString == "11101"){
			output += "Weather";
		}
		else if(myString == "11110"){
			output += "Emergency";
		}
		else if(myString == "11111"){
			output += "Unassigned";
		}

	}

	return output;
}
