#ifndef YMIDAS_H
#define YMIDAS_H

#include <stdint.h>

#define ADC_V1785_MAX_CHANNLES 8

#define EVID_ADC     2
#define EVID_MCS     3
#define EVID_MADC32  4
#define EVID_RUNINFO 6

typedef struct 
{
  int MCSChannels;
  double DwellTime;
  double WaitBeforeNextCycle;
  int Cycles;
  int TapeEnabled;
  double CollectTime;
  double CollectDelay;
  double DecayTime;
  double DecayDelay;
  int SISInputChannels;
  char TargetID[255];
  double HPGePos;
  int LaserActive;
  char RunComment[511];
  double ProtonBeamCurrent;
  int IonSource;
  char TargetMaterial[255];
  int Scintillator;
  double TargetThickness;
  int MAdc32TSDivider;
} TRunInfo;

// This file defines the data structures written
// into MIDAS .mid files. They define the on-disk
// data format, they cannot be arbitrarily changed.

/// Event header

typedef struct {
  uint16_t fEventId;      ///< event id
  uint16_t fTriggerMask;  ///< event trigger mask
  uint32_t fSerialNumber; ///< event serial number
  uint32_t fTimeStamp;    ///< event timestamp in seconds
  uint32_t fDataSize;     ///< event size in bytes
}EventHeader_t;

/// Bank header

typedef struct {
  uint32_t fDataSize; 
  uint32_t fFlags; 
}BankHeader_t;

/// 16-bit data bank

typedef struct {
  char fName[4];      ///< bank name
  uint16_t fType;     ///< type of data (see midas.h TID_xxx)
  uint16_t fDataSize;
}Bank_t;

/// 32-bit data bank

typedef struct {
  char fName[4];      ///< bank name
  uint32_t fType;     ///< type of data (see midas.h TID_xxx)
  uint32_t fDataSize;
}Bank32_t;

typedef struct
{
  EventHeader_t fEventHeader; ///< event header
  char* fData;     ///< event data buffer
  int  fBanksN;    ///< number of banks in this event
  char* fBankList; ///< list of bank names in this event
}yield_midas_event;

int yieldMidasFindBank(const char* name, int *bklen, int *bktype, void **pdata, yield_midas_event *midasEvent);
uint8_t readYieldMidasFile(FILE *midasFile, yield_midas_event *midasEvent, uint8_t fDoByteSwap);

#endif

