/*
Comp Eng 3DY4 (Computer Systems Integration Project)

Copyright by Nicola Nicolici
Department of Electrical and Computer Engineering
McMaster University
Ontario, Canada
*/

#include "dy4.h"
#include "filter.h"
#include "fourier.h"
#include "genfunc.h"
#include "iofunc.h"
#include "logfunc.h"
#include <iostream>
#include <thread>
#include <queue>
#include <mutex>
#include <condition_variable>
#include <atomic>

float rf_Fs; 
float rf_Fc = 100e3; 
unsigned short int num_taps = 101;
int rf_decim;

float audio_Fc = 16e3;
float audio_Fs;
int audio_decim;
unsigned int block_size;
int audio_up;

float PLL_Fs;

int RDS_up;
int RDS_Decim;
int SPS;
float RDS_RS_output_Fs;
int mode = 0;
char path = 'm'; // default = mono


// Reads from stdin (UNIX pipe drives input)
void readStdinBlockData(unsigned int num_samples, unsigned int block_id, std::vector<float> &block_data) {
	std::vector<char> raw_data(num_samples);
	std::cin.read(reinterpret_cast<char*>(&raw_data[0]), num_samples*sizeof(char));
	for(int k = 0; k < (int)num_samples; k++) {
		// automatically normalizes the data to the range of -1 to +1 
		block_data[k] = float(((unsigned char)raw_data[k]-128)/128.0);
	}

}

void delayBlock(const std::vector<float>& input_block, std::vector<float>& output_block, std::vector<float>& state_block) {
    output_block.clear(); // Clear the output block

    // Insert state_block elements into output_block
    output_block.insert(output_block.end(), state_block.begin(), state_block.end());

    // Insert input_block elements into output_block, excluding the last len(state_block) elements
    output_block.insert(output_block.end(), input_block.begin(), input_block.end() - state_block.size());
	// Update state_block with the last len(state_block) elements of input_block
    state_block.assign(input_block.end() - state_block.size(), input_block.end());
}
//***********************************************PRODUCER*********************************************//
void my_produce(std::queue<std::vector<float>> &my_queue, std::mutex &my_mutex, std::condition_variable &my_cvar,std::atomic<int> &blockID){
	std::vector<float> I,Q, rf_coeff, I_ds, Q_ds, FmDemod, audio_filt, I_state, Q_state, audio_filt_state, block_data;
	
	float IDemod_state = 0.0;
	float QDemod_state = 0.0;

	I_state.resize(num_taps-1, 0.0);
	Q_state.resize(num_taps-1,0.0);
	block_data.resize(block_size);
	

	I.resize(block_data.size()/2);
	Q.resize(block_data.size()/2);
	
	
	impulseResponseLPF(rf_Fs, rf_Fc, num_taps, rf_coeff, 1);

	blockID = 0;
	std::cerr<<"Audio Process Starting" << std::endl;

	for (unsigned int block_id = 0; ;block_id++){
	
		readStdinBlockData(block_size, block_id, block_data);
		
		//stops when there is no moer data
		if((std::cin.rdstate()) != 0){
			std::cerr << "End of input stream" << std::endl;
			exit(1);
		}
		std::cerr << "Read block" << block_id <<std::endl;
		
		int index = 0;
		for(int i=0; i<block_data.size();i+=2){  // getting I and Q
			I[index] = block_data[i];
			Q[index] = block_data[i+1];
			index++;
		}
		
		blockconv_rs(I_ds, I, rf_coeff, I_state, rf_decim, 1);
		blockconv_rs(Q_ds, Q, rf_coeff, Q_state, rf_decim, 1);
		
		fmDemodArcan(I_ds, Q_ds, IDemod_state, QDemod_state, FmDemod);
	//**********************End of Demodulation******************************//	
		std::unique_lock<std::mutex> my_lock(my_mutex);
		int queue_lens = 3;
		//makes the producer thread wait until conditions are no longer met
		while (my_queue.size() >= queue_lens){
			my_cvar.wait(my_lock);
		}

		my_queue.push(FmDemod);
		blockID++;
		
		//std::cerr<<"Producer has pushed into the queue<<std::endl";
		my_cvar.notify_all();
		my_lock.unlock();
	}
}


/********************************************Consumer:Mono+Stereo******************************/
			// IF samples done
void my_monstereo(std::queue<std::vector<float>> &my_queue, std::mutex &my_mutex, std::condition_variable &my_cvar, std::atomic<int> &blockID){
	
	float sc_fb = 18.5e3; //beginning of band pass
	float sc_fe = 19.5e3; //end of the band pass
	//float sc_fs = 240e3; //sample rate

	float sce_fb = 22e3; //beginning of band pass
	float sce_fe = 54e3; //end of the band pass
	//float sce_fs = 240e3; //sample rate
	//*************Audio components************
	std::vector<float> stereo_carrier_h, stereo_channel_h, PLLinputblock, PLLinputblockState, PLLoutputblock, Stereo_Channel_Out,  \
	Stereo_Channel_OutState, audio_coeff, audio_filt, audio_filt_state, Mixer_output, Stereo_processing_coeff, Stereo_Processed, Stereo_processing_state, left_audio, right_audio, Mono, delay_block_state,FmDemod ;
	//*************************Mono*********************//
	impulseResponseLPF(audio_up*PLL_Fs, audio_Fc, audio_up*num_taps, audio_coeff, audio_up);
	audio_filt_state.resize(audio_up*num_taps-1, 0.0); //mono filter state
	
	//**********************Stereo*************
	//stereo channel extraction
	PLLinputblockState.resize(num_taps,0.0);
	Stereo_Channel_OutState.resize(num_taps-1, 0.0);
	delay_block_state.resize((num_taps -1)/2,0.0);
	Stereo_processing_state.resize(num_taps-1,0.0);

	bandPassFilter(sce_fb, sce_fe, PLL_Fs, num_taps,stereo_channel_h);
	
	//Stereo Carrier Recovery
	bandPassFilter(sc_fb, sc_fe, PLL_Fs, num_taps, stereo_carrier_h);
	impulseResponseLPF(audio_up*PLL_Fs, audio_Fc, audio_up*num_taps, Stereo_processing_coeff, audio_up);
	
	float integrator = 0.0;
	float phaseEstim = 0.0;
	float feedbackI = 1.0;
	float feedbackQ = 0.0;
	float ncoOutState = 1.0;
	float trigOffset = 0;
	//extracts each block of data
	while (1) {
		std::unique_lock<std::mutex> my_lock(my_mutex);
		
		while (my_queue.empty()) {
			my_cvar.wait(my_lock);
		}
		
		//extract block from queue
		FmDemod = my_queue.front();
		my_queue.pop();
		blockID++;
		my_cvar.notify_all();
		my_lock.unlock();
		//std::cerr << "Consumer audio extracts data from queue" << std::endl;

		//---------------------BEGIN AUDIO (MONO & STEREO) PROCESSING ---------------------//
		//Mono audio extraction
		
		delayBlock(FmDemod, audio_filt , delay_block_state);
		blockconv_rs(Mono, audio_filt, audio_coeff, audio_filt_state, audio_decim, audio_up); //convoluting audio_coff with FMdemod
		//blockconv_rs(audio_filt, FmDemod, audio_coeff, audio_filt_state, audio_decim, audio_up); //convoluting audio_coff with FMdemod
		//delayBlock(audio_filt, Mono , delay_block_state);

		//stereo
		//stereo channel extraction
		blockconv_rs(Stereo_Channel_Out, FmDemod, stereo_channel_h, Stereo_Channel_OutState, 1,1);

		//stereo carrier recovery
		blockconv_rs(PLLinputblock, FmDemod, stereo_carrier_h, PLLinputblockState, 1,1);
		//PLL
		fmPll(PLLoutputblock, PLLinputblock, 19e3, PLL_Fs, 2.0, 0.0, 0.01, integrator, phaseEstim ,feedbackI , feedbackQ, ncoOutState, trigOffset);
		
		Mixer_output.resize(Stereo_Channel_Out.size(),0.0);
		for(int i=0;i<Mixer_output.size();i++){
			Mixer_output[i] = 2.0*PLLoutputblock[i] * Stereo_Channel_Out[i];
		}

		blockconv_rs(Stereo_Processed, Mixer_output, Stereo_processing_coeff, Stereo_processing_state, audio_decim, audio_up);
		
		//combines mono with stereo
		left_audio.resize(Stereo_Processed.size(),0.0), right_audio.resize(Stereo_Processed.size(),0.0);
		for(int i=0;i<Stereo_Processed.size();i++){
			left_audio[i] = (Mono[i] + Stereo_Processed[i])/2.0;
			right_audio[i] = (Mono[i] - Stereo_Processed[i])/2.0; //right_audio[i] = (Stereo_Processed[i] - Mono[i])/2.0;
		}
		//*********END AUDIO PROCESSING***************************//

		//*********************BEGIN AUDIO WRITING************************//
		
		if (path == 'm') {
			
			std::vector<short int> audio_data(Mono.size());
			for (unsigned int k=0; k<audio_data.size();k++){
				if  (std::isnan(Mono[k])){
					audio_data[k] = 0;
				}
				else{
					audio_data[k] = static_cast<short int>(Mono[k] * 16384);
					
				}
			}
			fwrite(&audio_data[0], sizeof(short int), audio_data.size(), stdout);
		}

		else if (path == 's') {
			std::vector<float> Total(left_audio.size() + right_audio.size());
			int count = 0;
			for(int i =0;i<Total.size();i+=2){
				Total[i] = left_audio[count];
				Total[i+1] = right_audio[count];
				count++;
			}

			std::vector<short int> audio_data(Total.size());
			for (unsigned int k=0; k<audio_data.size();k++){
				if  (std::isnan(Total[k])){
					audio_data[k] = 0;
				}
				else{
					audio_data[k] = static_cast<short int>(Total[k] * 16384);
					
				}
			}
			fwrite(&audio_data[0], sizeof(short int), audio_data.size(), stdout);
		}
	}

		

}

//***************************RDS Consumer**************************
void my_RDS(std::queue<std::vector<float>> &my_queue, std::mutex &my_mutex, std::condition_variable &my_cvar, std::atomic<int> &blockID){
//*****************************RDS*******************************
    	//RDS Channel Extraction
    	float rds_fb = 54e3;
    	float rds_fe = 60e3;
    	//float IF_fs = 240e3; ///changes based on the mode
    	float rds_fs; //depends on the mode
    	std::vector<float> Fm_Demod, rds_channel, rds_channel_state, rds_channel_coeff;
    	rds_channel_state.resize(num_taps,0.0);
 
	//*************RDS Channel Extraction***************
	bandPassFilter(rds_fb, rds_fe, PLL_Fs, num_taps, rds_channel_coeff);
	    
	int block_id = 0;
	//RDS Carrier Recovery
	float rds_rec_fb = 113.5e3;
	float rds_rec_fe = 114.5e3;
	std::vector<float> rds_carrier_coeff, rds_carrier_state;
	bandPassFilter(rds_rec_fb, rds_rec_fe, PLL_Fs, num_taps, rds_carrier_coeff);
	rds_carrier_state.resize(num_taps-1,0.0);
    
   	std::vector<float> PLLinputblock, PLLinputblockState, PLLoutputblock;

	std::vector<float> delay_block_state, delayblockInput, rds_channel_delay;
	delay_block_state.resize((num_taps -1)/2,0.0);
	float integrator = 0.0;
	float phaseEstim = 0.0;
	float feedbackI = 1.0;
	float feedbackQ = 0.0;
	float ncoOutState = 1.0;
	float trigOffset = 0;

    	std::vector<float> MixerOutput, rds_resample_coeff, rds_resample_state, RRCInputBlock;
	impulseResponseLPF(RDS_up*PLL_Fs, 3e3, RDS_up*num_taps, rds_resample_coeff, RDS_up);
	
	rds_resample_state.resize(num_taps-1,0.0);
	
	std::vector<float> RCC_coeff, RCCOutputBlock, RCCInputblock_state;
	RCCInputblock_state.resize(num_taps-1,0.0);
	impulseResponseRootRaisedCosine(RDS_RS_output_Fs, num_taps, RCC_coeff);
	int starting_point = 0;
	int Manch_Decode_state = 2;
	std::vector<int> rds_CDR_Pairs, Diff_Input,Diff_Output, Frame_Sync_state;
	int Diff_state = 0;
	bool in_sync = false;
   	 //happens one block at a time
    	while (1){
        	std::unique_lock<std::mutex> my_lock(my_mutex);
        
        	while (my_queue.empty()) {
            		my_cvar.wait(my_lock);
        	}
        
	        //extract block from queue
	        Fm_Demod = my_queue.front(); //accesses element at the front of the queue
	        my_queue.pop(); 
	        blockID++;
	        my_cvar.notify_all();
	        my_lock.unlock();
	 
	        //******************RDS processing Begins***************************

	        //RDS channel extraction
	        blockconv_rs(rds_channel, Fm_Demod, rds_channel_coeff, rds_channel_state, 1, 1);
        
		delayblockInput = rds_channel; 
		delayBlock(delayblockInput, rds_channel_delay , delay_block_state);
		
		for(int i=0;i<rds_channel.size();i++){
			rds_channel[i] = rds_channel[i]*rds_channel[i];
		}
		
		blockconv_rs(PLLinputblock, rds_channel, rds_carrier_coeff, rds_carrier_state, 1, 1);

       		fmPll(PLLoutputblock, PLLinputblock, 114e3, PLL_Fs, 0.5, -(1.1*PI)/8.0, 0.001, integrator, phaseEstim ,feedbackI , feedbackQ, ncoOutState, trigOffset);
		
		if (blockID == 5){
			std::vector<float> vector_index;
			genIndexVector(vector_index, PLLoutputblock.size());
			logVector("bruh", vector_index , PLLoutputblock);
			
		}

		MixerOutput.resize(rds_channel_delay.size(), 0.0);
		for(int i=0;i<MixerOutput.size();i++){
			MixerOutput[i] = 2.0*rds_channel_delay[i] * PLLoutputblock[i];
		}
		
		blockconv_rs(RRCInputBlock, MixerOutput, rds_resample_coeff, rds_resample_state, RDS_Decim, RDS_up);
	
		blockconv_rs(RCCOutputBlock, RRCInputBlock, RCC_coeff, RCCInputblock_state, 1,1);
		
		max_mogging_start_point(RCCOutputBlock, SPS, starting_point);
		
		if (!in_sync && block_id % 15 == 0){
			for(int i=0;i<SPS;i++){RCCOutputBlock.erase(RCCOutputBlock.begin());}
			
		}
		rds_signal_grab(RCCOutputBlock, rds_CDR_Pairs, starting_point, SPS);
		
		manchester_decode(rds_CDR_Pairs, Diff_Input, Manch_Decode_state);
		
		diff_decode(Diff_Input, Diff_Output, Diff_state);
		
		Frame_Syncronization(Diff_Output, Frame_Sync_state, in_sync);
		
		block_id++;
	}
}

int main(int argc, char* argv[])
{
	// binary files can be generated through the
	// Python models from the "../model/" sub-folder
	/* 
	const std::string in_fname = "../data/fm_demod_10.bin";
	std::vector<float> bin_data;
	readBinData(in_fname, bin_data);*/

	// generate an index vector to be used by logVector on the X axis
	//std::vector<float> vector_index;
	//genIndexVector(vector_index, bin_data.size());
	// log time data in the "../data/" subfolder in a file with the following name
	// note: .dat suffix will be added to the log file in the logVector function
	//logVector("demod_time", vector_index, bin_data);

	// take a slice of data with a limited number of samples for the Fourier transform
	// note: NFFT constant is actually just the number of points for the
	// Fourier transform - there is no FFT implementation ... yet
	// unless you wish to wait for a very long time, keep NFFT at 1024 or below
	//std::vector<float> slice_data = \
		std::vector<float>(bin_data.begin(), bin_data.begin() + NFFT);
	// note: make sure that binary data vector is big enough to take the slice

	// declare a vector of complex values for DFT
	//std::vector<std::complex<float>> Xf;
	// ... in-lab ...
	// compute the Fourier transform
	// the function is already provided in fourier.cpp

	// compute the magnitude of each frequency bin
	// note: we are concerned only with the magnitude of the frequency bin
	// (there is NO logging of the phase response)
	//std::vector<float> Xmag;
	// ... in-lab ...
	// compute the magnitude of each frequency bin
	// the function is already provided in fourier.cpp

	// log the frequency magnitude vector
	//vector_index.clear();
	//genIndexVector(vector_index, Xmag.size());
	//logVector("demod_freq", vector_index, Xmag); // log only positive freq

	// for your take-home exercise - repeat the above after implementing
	// your OWN function for PSD based on the Python code that has been provided
	// note the estimate PSD function should use the entire block of "bin_data"
	//
	// ... complete as part of the take-home ...
	//
	//int mode = 0;
	//char path = 'm'; // default = mono

	
	if (argc < 2) {
		std::cerr << "Operating in default mode 0" << std::endl;
	} else if (argc == 2){
		mode = atoi(argv[1]);
		if (mode > 3) {
			std::cerr << "Wrong mode " << mode << std::endl;
			exit(1);
		} 
	} else if (argc == 3) {
        // First, parse the mode as before
        mode = atoi(argv[1]);
        if (mode > 3) {
            std::cerr << "Wrong mode " << mode << std::endl;
            exit(1);
        }

        path = argv[2][0]; // Taking the first character of the third argument
        if (path != 'm' && path != 's' && path != 'r') {
            std::cerr << "Invalid character mode: " << path << std::endl;
            exit(1);
        }
	}
	
	else {
		std::cerr << "Usage: " << argv[0] << std::endl;
        std::cerr << "or " << std::endl;
        std::cerr << "Usage: " << argv[0] << " <mode> [<character>]" << std::endl;
        std::cerr << "\t\t <mode> is a value from 0 to 3 " << std::endl;
        std::cerr << "\t\t <character> is one of 'm', 's', or 'r' (optional)" << std::endl;
		exit(1);
		
	}
	
	std::cerr << "Operating in mode: " << mode << std::endl;

	
	
	if (mode == 0){
		rf_Fs = 240e4; 
		rf_decim = 10;
		audio_up = 1;
		audio_Fs = 48e3;
		audio_decim = 5;
		PLL_Fs = 240e3;
		RDS_up = 551;
		RDS_Decim = 1920;
		SPS = 29;
		RDS_RS_output_Fs = 68.875e3;
		block_size = 1024*2 * rf_decim * audio_decim* 2;
	}
	else if(mode == 1){
		rf_Fs = 960e3; 
		rf_decim = 6;
		audio_up = 1;
		audio_Fs = 40e3;
		audio_decim = 4;
		PLL_Fs = 160e3;
		block_size = 1024 * rf_decim * audio_decim* 2;
		//block_size = 1024 * rf_decim * audio_decim* 2;
		//std::cerr << "bomba clat we in mode 1 " << std::endl;
	}
	else if(mode == 2){
		rf_Fs = 240e4; 
		rf_decim = 10;
		audio_up = 147;
		audio_Fs = 44.1e3;
		audio_decim = 800;
		PLL_Fs = 240e3;
		RDS_up = 133;
		RDS_Decim = 960;
		SPS = 14;
		RDS_RS_output_Fs = 33.25e3;
		block_size = 1470 * rf_decim * audio_decim/audio_up* 2;
	}
	else if(mode == 3){
		rf_Fs = 288e4; 
		rf_decim = 10;
		audio_up = 49;
		audio_Fs = 44.1e3;
		audio_decim = 320;
		PLL_Fs = 288e3;
		block_size = 980 * rf_decim * audio_decim/audio_up* 2;
	}
	
	

	//int blockID = 0;
	const int queue_size = block_size;
	std::queue<std::vector<float>> my_queue;
	std::mutex my_mutex;
	std::condition_variable my_cvar;
	std::atomic<int> blockID;
	
	//making the threads
	std::thread RF_Producer_Thread = std::thread(my_produce, std::ref(my_queue), std::ref(my_mutex), std::ref(my_cvar), std::ref(blockID));
	std::thread MONSTEREO_Consumer_Thread = std::thread(my_monstereo, std::ref(my_queue), std::ref(my_mutex), std::ref(my_cvar), std::ref(blockID));
	//std::thread RF_Producer_Thread = std::thread(my_produce, std::ref(queue), std::ref(my_mutex), std::ref(my_cvar));
	
	RF_Producer_Thread.join();
	MONSTEREO_Consumer_Thread.join();
	return 0;
}
