#ifndef Y2S_H
#define Y2S_H

#include <math.h>
#include <stdint.h> //allows uint8_t and similiar types

#include "yield-midas-format.h"
#include "smol-format.h"

#define MAX_YIELD_CH 32
#define HIT_BUFSIZE 128 //number of hits to cache when building events
#define MAX_EVTS_IN_BUF HIT_BUFSIZE //maxiumum number of events that can be contained in the hit buffer
#define EVT_BUILD_WINDOW 4000.0f //event build window size (full width), in nanoseconds 

int iLegacyLevel; //flag to differentiate between the different ADC types historically used for yield station data collection
int iAdcChannelID;
TRunInfo *pRunInfo;

double yieldCalPar[MAX_YIELD_CH][3]; //2nd index: const, lin, quad
yield_hit hitBuf[HIT_BUFSIZE]; //buffer to store hits for event building
uint16_t hitBuildFlag[HIT_BUFSIZE]; //=0 if the corresponding hit in the buffer hasn't been / isn't being built into an event yet
uint8_t numHitsInEvt[MAX_EVTS_IN_BUF];
int numHitsinBuf;

uint64_t numSortedEvts;

#endif

