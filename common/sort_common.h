#ifndef sort_common_h
#define sort_common_h

#include <stdio.h>
#include <string.h>
#include "smol-format.h"

#define NHPGERING 6 //number of TIGRESS rings
#define NTIGSEGRING 13 //number of TIGRESS segment rings (last ring contains hits with no segments)
#define NGRIFPOS 16 //number of GRIFFIN positions (clovers)

#define MAX_NUM_PARTICLE 4 //maximum particle multiplicity

#define MAXNUMHPGEHIT 64 //maximum number of HPGe hits per event

#define AMU 931.4941 //atomic mass unit, MeV/c^2

#define S32K 32768 //maximum number of channels per spectrum in .mca and .fmca (changing breaks file compatibility)

#define MIN_HPGE_EAB 5 //minimum HPGe energy (in keV) for addback

#define PI 3.14159265359

//default timing gates
#define ADDBACK_TIMING_GATE            200.0 //maximum time (in ns) that can separate events which will be summed in addback
#define COINC_TIMING_GATE_MIN         -50.0 //minimum time (in ns) that can separate sorted coincidences (following addback), previously -30
#define COINC_TIMING_GATE_MAX          50.0 //maximum time (in ns) that can separate sorted coincidences (following addback), previously 30
#define COINC_TIMING_GATE_1CFDFAIL_MIN  -150.0 //previously -150
#define COINC_TIMING_GATE_1CFDFAIL_MAX  150.0 //previously 150
#define COINC_TIMING_GATE_2CFDFAIL_MIN  -80.0 //previously -80
#define COINC_TIMING_GATE_2CFDFAIL_MAX  80.0 //previously 80
#define LE_COINC_TIMING_GATE_MIN        0.0 //in timestamp units
#define LE_COINC_TIMING_GATE_MAX        5.0 //in timestamp units
//be permissive for summing spectra (in principle should be [0, 1000.0] based on programmable deadtime), excluding prompt 180 degree coincidences around tDiff=0 gets rid of 1022 and non-sum peaks like 1477
//if the window is set too wide (eg. [250,2500]), then time-random sum peaks (eg. 685+685) are oversized compared to others, particularly in later runs 
#define SUM_TIMING_GATE_MIN            0.0 //minimum time (in timestamp units) that can separate sorted coincidences (following addback), affects summing histograms (should reflect the maximum amount of time between hits where they would be read out as a sum, ie. the prg_ddtm MIDAS template parameter)
#define SUM_TIMING_GATE_MAX            100.0 //maximum time (in timestamp units) that can separate sorted coincidences (following addback), affects summing histograms (should reflect the maximum amount of time between hits where they would be read out as a sum, ie. the prg_ddtm MIDAS template parameter)
#define TRANDOM_GATE_MIN               500.0
#define TRANDOM_GATE_MAX               1800.0
#define LE_TRANDOM_GATE_MIN            50.0 //in timestamp units
#define LE_TRANDOM_GATE_MAX            180.0 //in timestamp units

//GLOBAL VARIABLES
//(static to avoid multiple declaration when linking)
static int noPileupKValue = 379; //should be modified for the specific dataset being analyzed

//FUNCTION PROTOTYPES
static int readSMOLEvent(FILE *inp, const uint64_t smolVersion, sorted_evt *sortedEvt);
static int checkSMOLCompat(const uint64_t compatValue, const uint64_t smolVersion);

#endif
