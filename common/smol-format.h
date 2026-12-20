#ifndef SMOLFMT_H
#define SMOLFMT_H

#include <stdint.h> //allows uint8_t and similiar types

// structs defining the SMOL event list format used by Jonathan for sorting data,
// which can then be processed by external sort codes

// This format is optimized for the smallest possible filesize, as disk read is the
// typical bottleneck when sorting (after ROOT, which is always the biggest 
// bottleneck, and which my entire sorting pipeline has been designed to avoid).

// At the start of the SMOL event list file (before any of the event data), there is a single 
// uint64_t header value, formatted as follows:
//   - Bits 0 - 48: total number of events in the file
//     - Hopefully we never need more than 2.8E14 events per file.
//   - Bits 49 - 63: SMOL event list type
//     - Describes the header and event format for SMOL files. This allows the file 
//       specfication to be expanded to include different 
//       sorted_evt formats, so that different experiment types can have optimized event list 
//       formats only containing the info relevant for that experiment (so that eg. 
//       ancillary detector metadata isn't saved for experiments that only use GRIFFIN).
//     - Values can be:

#define HPGE_ONLY 0 //HPGe event data only. No additional file header information 
                    //prior to event data.
#define HPGE_ONLY_WITH_PILEUP_CTRS 1 //HPGe event data only. Prior to event data, 
                                    //after the first uint64_t header 
																		//value,there are 16 uint64_t values specifying 
																		//the number of hits of each pileup type.
#define YIELD_STATION 10 //yield station: 1 HPGe, multiple plastic scintillators and 
                         //PIN diodes

// The remainder of the event list file consists of event header structs written to 
// disk, followed by structs containing detector hit data for that event, Each hit in 
// an event is written sequentially to disk.

// For HPGe-only data, an event is written as:
	// evt_header_hpge
	//  hpge_hit
	//  hpge_hit
	//  ...
	// (where the number of hpge_hit structs equals evt_header_hpge->numHPGeHits)

// For yield station data, if the event contains more than one hit, it will start
// with a header uint8_t containing the number of hits in bits 0-5, with bit 6 set
// and bit 7 unset for validation.
// The event will then consist of yield_hit struct(s) for each hit.

//File extension: .smol

#define MAX_EVT_HIT 64

typedef struct
{
	uint8_t numHPGeHits; // number of HPGe array hits
	uint8_t metadata; // bit 0: TIGRESS (on) or GRIFFIN (off)
	                  // bit 1: any suppressor fired
										// bit 7: always set, for data validation
	double evtTimeNs; // time of the first hit, in ns - float 
	                  // doesn't have enough precision
}evt_header_hpge;

typedef struct
{
	float timeOffsetNs; // CFD time relative to evtTimeNs, CFD time if the 
	                    // CFD fail flag is not set, otherwise timestamp-derived time
	float energy; // calibrated energy in keV
	uint8_t tsDiff; // number of leading edge timestamps that this hit differs
	                // from the first hit in the event (=255 if difference is >= 255)
	uint8_t core; // bits 0-5: HPGe crystal, 0-indexed 
	              // bit 6: CFD fail flag (|ts time - CFD time| > 300 ns) 
								// bit 7: pileup flag (in case we want to discard pileup later)
}hpge_hit;

typedef struct
{
	uint8_t chan; // bits 0-5: detector channel number
								// bit 6: unused (to differentiate this value from the header)
								// bit 7: always set, for data validation
	float energy; // calibrated energy in keV
	double timeNs; // time of the hit in nanoseconds
	
}yield_hit;


//structs to hold an event resident in memory,
//not used in the actual file written to disk

typedef struct
{
	uint8_t chan; // detector channel number
	float energy; // calibrated energy in keV
	double timeNs; // time of the hit in microseconds
	uint8_t tsDiff; // passthrough from hpge_hit
	
}detector_hit;

typedef struct
{
	uint8_t numHPGeHits; // number of HPGe array hits
	uint8_t numPINHits; //number of PIN diode hits
	uint8_t numScintHits; //number of scintillator hits
	uint8_t metadata; // passthrough from evt_header_hpge
}evt_header;

//struct to hold an event resident in memory,
//not used in the actual file written to disk
typedef struct
{
	evt_header header;
	detector_hit hpgeHit[MAX_EVT_HIT]; //HPGe, non-addback
	detector_hit pinHit[MAX_EVT_HIT]; //PIN diode
	detector_hit scintHit[MAX_EVT_HIT]; //scintillator
}sorted_evt;

#endif
