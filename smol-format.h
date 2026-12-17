#ifndef SMOLFMT_H
#define SMOLFMT_H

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

// For yield station data, each event contains only one hit, so the remainder of the
// event list file only contains yield_hit structs written sequentially to disk

//File extension: .smol

#include <stdint.h> //allows uint8_t and similiar types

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

//struct to hold an event resident in memory,
//not used in the actual file written to disk
typedef struct
{
	evt_header_hpge header;
	hpge_hit hpgeHit[MAX_EVT_HIT]; //non-addback
}sorted_evt_hpge;

//yield station data detector types
#define YIELD_HPGE 0
#define YIELD_SCINT 1
#define YIELD_PIN 2

typedef struct
{
	uint8_t typeAndCh; // bits 0-2: detector type (YIELD_HPGE, YIELD_SCINT, 
	                   // or YIELD_PIN)
	                   // bits 3-6: detector channel number
										 // bit 7: always set, for data validation
	float energy; // calibrated energy in keV
	float timeUs; // time of the hit in microseconds
	
}yield_hit;

#endif
