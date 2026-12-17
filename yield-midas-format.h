#ifndef YMIDAS_H
#define YMIDAS_H

#include <stdint.h>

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

uint8_t readYieldMidasFile(FILE *midasFile, yield_midas_event *midasEvent, uint8_t fDoByteSwap);

#endif

