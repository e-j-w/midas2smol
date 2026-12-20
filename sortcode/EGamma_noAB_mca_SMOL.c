//Generates DMCA format spectra

#define EGamma_noAB_mca_SMOL_c
#include "sort_common.c"
#include "EGamma_noAB_mca_SMOL.h"

void WriteData(const char* outName){

  printf("Writing gated histogram to: %s\n", outName);

  FILE *out;
  if((out = fopen(outName, "w")) == NULL){ //open the file
    printf("ERROR: Cannot open the output file: %s\n", outName);
    return;
  }else{
    fwrite(&mcaOut,sizeof(mcaOut),1,out);
    fclose(out);
  }

}

uint64_t SortData(char const *sfile, const double keVPerBin, const uint8_t discardPileup){

  FILE *inp = fopen(sfile, "rb");
  printf("File %s opened\n", sfile);

  //advertise format compatibility
  uint64_t smolCompat = 0;
  smolCompat |= (uint64_t)(1ULL << HPGE_ONLY);
  smolCompat |= (uint64_t)(1ULL << HPGE_ONLY_WITH_PILEUP_CTRS);
  smolCompat |= (uint64_t)(1ULL << YIELD_STATION);

  uint64_t sentries = 0U;
  uint64_t pileupCtrs[16];
  fread(&sentries,sizeof(uint64_t),1,inp);
  uint64_t smolVersion = (uint64_t)(sentries >> 48);

  if(checkSMOLCompat(smolCompat, smolVersion)==0){
    fclose(inp);
    exit(-1);
  }

  if(smolVersion == HPGE_ONLY_WITH_PILEUP_CTRS){
    fread(&pileupCtrs,sizeof(pileupCtrs),1,inp);
    printf("\nNumber of hits of each pileup type:\n");
    uint64_t totalHits = 0;
    for(uint8_t i=0; i<16; i++){
      printf("Pileup type %2u: %Lu\n",i,pileupCtrs[i]);
      totalHits += pileupCtrs[i];
    }
    printf("Total hits:     %Lu\n",totalHits);
    long double frac = (long double)(pileupCtrs[1])/((long double)(totalHits));
    printf("Fraction of hits with type 1 (no pileup): %Lf\n",frac);
  }
  sentries &= 0xFFFFFFFFFFFF; // only first 48 bits specify number of events
  sorted_evt sortedEvt;

  printf("\nSorting events...\n");
  for(uint64_t jentry = 0; jentry < sentries; jentry++){

    //read event
    if(readSMOLEvent(inp,smolVersion,&sortedEvt)==0){
      printf("ERROR: bad event data in entry %u.\n",jentry);
      exit(-1);
    }

    for(int hpgeHitInd = 0; hpgeHitInd < sortedEvt.header.numHPGeHits; hpgeHitInd++){

      if((discardPileup == 1) && (sortedEvt.hpgeHit[hpgeHitInd].chan & ((uint8_t)(1) << 7))){
        continue; //skip pileup hit
      }else if((discardPileup == 2) && (!(sortedEvt.hpgeHit[hpgeHitInd].chan & ((uint8_t)(1) << 7)))){
        continue; //skip non-pileup hit
      }

      if(sortedEvt.hpgeHit[hpgeHitInd].energy > MIN_HPGE_EAB){
        int eGamma = (int)(sortedEvt.hpgeHit[hpgeHitInd].energy/keVPerBin);
        if(eGamma>=0 && eGamma<S32K){
          mcaOut[eGamma]++;
        }
      }
    }

    if (jentry % 1000 == 0)
      printf("Entry %u of %u, %f%% complete\r", jentry, sentries, 100 * jentry / sentries);
  } // analysis tree

  printf("Entry %u of %u, 100%% complete\n", sentries, sentries);
  
  fclose(inp);
  
  return sentries;

}

int main(int argc, char **argv){

  const char *sfile;
  const char *outfile;
  double keVPerBin = 1.0;
  uint8_t discardPileup = 0;
  printf("Starting EGamma_noAB_mca_SMOL\n");

  if((argc < 3)||(argc > 5)){
    printf("Generates dmca gamma-ray sinlges spectra.\n");
    printf("Arguments: EGamma_noAB_mca_SMOL smol_file output_dmca_file keV_per_bin discard_pileup\n");
    printf("  *smol_file* can be a single SMOL tree (extension .smol), or a list of SMOL trees (extension .list, one filepath per line).\n");
    printf("  *keV_per_bin* defaults to 1 if not specified.\n");
    printf("  *discard_pileup* can be either 0 (false, default if not specified), 1 (true), or 2 (only use pileup hits).\n");
    return 0;
  }else{
    sfile = argv[1];
    outfile = argv[2];
    if(argc > 3){
      keVPerBin = atof(argv[3]);
      if(argc > 4){
        discardPileup = atoi(argv[4]);
        if(discardPileup > 2){
          printf("ERROR: Invalid value for discard_pileup!\n");
          printf("  *discard_pileup* can be either 0 (false, default if not specified), 1 (true), or 2 (only use pileup hits).\n");
          return 0;
        }
      }
    }
  }

  if(keVPerBin <= 0.0){
    printf("ERROR: Invalid keV/bin factor (%f)!\n",keVPerBin);
    return 0;
  }
  memset(mcaOut,0,sizeof(mcaOut)); //zero out output spectrum

  const char *dot = strrchr(sfile, '.'); //get the file extension
  if(dot==NULL){
    printf("ERROR: couldn't get SMOL tree or list file name.\n");
    return 0;
  }

  if(discardPileup == 1){
    printf("Discarding pileup hits.\n");
  }else if(discardPileup == 2){
    printf("Only taking pileup hits.\n");
  }

  uint64_t numSepEvts = 0U;
  if(strcmp(dot + 1, "smol") == 0){
    printf("SMOL tree: %s\nOutput file: %s\n%0.2f keV per bin\n", sfile, outfile, keVPerBin);
    numSepEvts += SortData(sfile, keVPerBin, discardPileup);
  }else if(strcmp(dot + 1, "list") == 0){
    printf("SMOL tree list: %s\nOutput file: %s\n%0.2f keV per bin\n", sfile, outfile, keVPerBin);
    
    FILE *listfile;
    char str[256];

    if((listfile=fopen(sfile,"r"))==NULL){
      printf("ERROR: Cannot open the list file: %s\n");
      return 0;
    }else{
      while(!(feof(listfile))){//go until the end of file is reached
        if(fgets(str,256,listfile)!=NULL){ //get an entire line
          str[strcspn(str, "\r\n")] = 0;//strips newline characters from the string
          numSepEvts += SortData(str, keVPerBin, discardPileup);
        }
      }
    }
  }else{
    printf("ERROR: improper file extension for SMOL tree or list (should be .smol or .list).\n");
    return 0;
  }
  
  WriteData(outfile);
  printf("Wrote %u separated events to: %s\n", numSepEvts, outfile);

  return 0;
}
