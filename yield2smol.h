#ifndef Y2S_H
#define Y2S_H

#include <stdint.h> //allows uint8_t and similiar types

#include "yield-midas-format.h"
#include "smol-format.h"

#define MAX_YIELD_CH 32

int iLegacyLevel; //flag to differentiate between the different ADC types historially used for yield station data collection
int iAdcChannelID;
TRunInfo *pRunInfo;

double yieldCalPar[MAX_YIELD_CH][3]; //2nd index: const, lin, quad

#endif

