//File contains common functions which all other sort codes
//have access to

#define sort_common_c
#include "sort_common.h"

inline static double isTIGRESSData(const sorted_evt *evt){return evt->header.metadata & 1U;};

//reads an event into the sortedEvt struct,
//returns the number of events read
static int readSMOLEvent(FILE *inp, const uint64_t smolVersion, sorted_evt *sortedEvt){
	//read event
	memset(sortedEvt,0,sizeof(sorted_evt));
	if((smolVersion == HPGE_ONLY) || (smolVersion == HPGE_ONLY_WITH_PILEUP_CTRS)){
		evt_header_hpge headerHPGe;
		fread(&headerHPGe,sizeof(evt_header_hpge),1,inp);
		sortedEvt->header.numHPGeHits = headerHPGe.numHPGeHits;
		sortedEvt->header.metadata = headerHPGe.metadata;
		if(!(sortedEvt->header.metadata & (1U << 7))){
			return 0; //validation bit not set
		}
		double evtTimeNs = headerHPGe.evtTimeNs;
		for(uint8_t i = 0; i<sortedEvt->header.numHPGeHits;i++){
			float timeOffsetNs = 0.0f;
			fread(&timeOffsetNs,sizeof(float),1,inp);
			sortedEvt->hpgeHit[i].timeNs = evtTimeNs + timeOffsetNs;
			fread(&sortedEvt->hpgeHit[i].energy,sizeof(float),1,inp);
			fread(&sortedEvt->hpgeHit[i].tsDiff,sizeof(uint8_t),1,inp);
			fread(&sortedEvt->hpgeHit[i].chan,sizeof(uint8_t),1,inp);
		}
		return 1;
	}else if(smolVersion == YIELD_STATION){
		yield_hit yh;
		fread(&yh,sizeof(yield_hit),1,inp);
		//check validation bit
		if(yh.chan & (1U << 7)){
			//hit validation passed, single hit event
			switch(yh.chan & 63U){
				case 0:
					//single HPGe
					sortedEvt->header.numHPGeHits = 1;
					sortedEvt->hpgeHit[0].energy = yh.energy;
					sortedEvt->hpgeHit[0].chan = (uint8_t)(yh.chan & 63U);
					sortedEvt->hpgeHit[0].timeNs = (double)(yh.timeUs)*1000.0;
					break;
				case 19:
					//single scintillator
					sortedEvt->header.numScintHits = 1;
					sortedEvt->scintHit[0].energy = yh.energy;
					sortedEvt->scintHit[0].chan = (uint8_t)(yh.chan & 63U);
					sortedEvt->scintHit[0].timeNs = (double)(yh.timeUs)*1000.0;
					break;
			}
			return 1;
		}else if(yh.chan & (1U << 6)){
			//multi-hit event, first uint8_t is a header
			uint8_t numHits = (uint8_t)(yh.chan & 63U);
			fseek(inp,-1*((long)sizeof(yield_hit) - 1),SEEK_CUR); //go back to start of first hit
			for(uint8_t i=0; i<numHits; i++){
				fread(&yh,sizeof(yield_hit),1,inp);
				if(!(yh.chan & (1U << 7))){
					return 0; //validation bit not set
				}else{
					switch(yh.chan & 63U){
						case 0:
							//HPGe
							sortedEvt->header.numHPGeHits++;
							sortedEvt->hpgeHit[0].energy = yh.energy;
							sortedEvt->hpgeHit[0].chan = (uint8_t)(yh.chan & 63U);
							sortedEvt->hpgeHit[0].timeNs = (double)(yh.timeUs)*1000.0;
							break;
						case 19:
							//scintillator
							sortedEvt->header.numScintHits++;
							sortedEvt->scintHit[0].energy = yh.energy;
							sortedEvt->scintHit[0].chan = (uint8_t)(yh.chan & 63U);
							sortedEvt->scintHit[0].timeNs = (double)(yh.timeUs)*1000.0;
							break;
						default:
							break;
					}
				}
			}
			return 1;
		}
	}
	return 0;
}

static int checkSMOLCompat(const uint64_t compatValue, const uint64_t smolVersion){
	if(smolVersion >= 64){
		printf("ERROR: Cannot determine SMOL compatibility for version %u.\n",smolVersion);
		return 0;
	}

	if(compatValue & (uint64_t)(1ULL << smolVersion)){
		return 1;
	}else{
		switch(smolVersion){
			case HPGE_ONLY:
				printf("ERROR: Sort code is incompatibile with HPGe formatted SMOL files.\n");
				break;
			case HPGE_ONLY_WITH_PILEUP_CTRS:
				printf("ERROR: Sort code is incompatibile with HPGe + pileup counter formatted SMOL files.\n");
				break;
			case YIELD_STATION:
				printf("ERROR: Sort code is incompatibile with yield station formatted SMOL files.\n");
				break;
			default:
				printf("ERROR: SMOL file format is unknown (%u).\n",smolVersion);
				break;
		}
	}
	return 0;
}

