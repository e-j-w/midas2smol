//File contains common functions which all other sort codes
//have access to

#define sort_common_c
#include "sort_common.h"

inline static double isTIGRESSData(const sorted_evt *evt){return evt->header.metadata & 1U;};

void addYieldHit(sorted_evt *sortedEvt, yield_hit *yh){
	switch(yh->chan & 63U){
		case 0:
			//HPGe
			if(sortedEvt->header.numHPGeHits < MAX_EVT_HIT){
				sortedEvt->hpgeHit[sortedEvt->header.numHPGeHits].energy = yh->energy;
				sortedEvt->hpgeHit[sortedEvt->header.numHPGeHits].chan = (uint8_t)(yh->chan & 63U);
				sortedEvt->hpgeHit[sortedEvt->header.numHPGeHits].timeNs = yh->timeNs;
				sortedEvt->header.numHPGeHits++;
			}
			break;
		case 1:
		case 2:
		case 3:
		case 4:
			//PIN diode
			if(sortedEvt->header.numPINHits < MAX_EVT_HIT){
				sortedEvt->pinHit[sortedEvt->header.numPINHits].energy = yh->energy;
				sortedEvt->pinHit[sortedEvt->header.numPINHits].chan = (uint8_t)(yh->chan & 63U);
				sortedEvt->pinHit[sortedEvt->header.numPINHits].timeNs = yh->timeNs;
				sortedEvt->header.numPINHits++;
			}
			break;
		case 16:
		case 17:
		case 18:
		case 19:
			//scintillator
			if(sortedEvt->header.numScintHits < MAX_EVT_HIT){
				sortedEvt->scintHit[sortedEvt->header.numScintHits].energy = yh->energy;
				sortedEvt->scintHit[sortedEvt->header.numScintHits].chan = (uint8_t)(yh->chan & 63U);
				sortedEvt->scintHit[sortedEvt->header.numScintHits].timeNs = yh->timeNs;
				sortedEvt->header.numScintHits++;
			}
			break;
		default:
			printf("Unknown yield station channel: %u\n",yh->chan & 63U);
			break;
	}
}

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
			addYieldHit(sortedEvt,&yh);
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
					addYieldHit(sortedEvt,&yh);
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

