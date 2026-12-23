//use the Makefile!

#define SortDiagnosticsS_cxx
#include "sort_common.c"
#include "SortDiagnosticsSMOL.h"

using namespace std;

//timing windows
const Double_t hpgehpgeTGate[2] = {-30, 30}; // narrow HPGe - HPGe timing window (ns)
const Double_t hpgehpgeTSGate[2] = {0, 6}; // narrow HPGe - HPGe timing window (timestamp units)
const Double_t hpgehpgeTRandGate[2] = {1300, 2000}; // time-random HPGe - HPGe timing window (ns)

void WriteData(const char* outName){

  printf("Writing histograms to: %s\n", outName);

  TFile *myfile = new TFile(outName, "RECREATE");
  myfile->cd();
  TDirectory *hpgedir = myfile->mkdir("HPGe");
  hpgedir->cd();
  hpgeList->Write();
  myfile->cd();

  if(smolVersion == YIELD_STATION){
    TDirectory *pindir = myfile->mkdir("PIN_diode");
    pindir->cd();
    pinList->Write();
    myfile->cd();
  }

  TDirectory *timingdir = myfile->mkdir("Timing");
  timingdir->cd();
  timingList->Write();
  myfile->cd();

  if((smolVersion == HPGE_ONLY)||(smolVersion == HPGE_ONLY_WITH_PILEUP_CTRS)){
    TDirectory *hpgehpgedir = myfile->mkdir("HPGe_HPGe");
    hpgehpgedir->cd();
    hpgehpgeList->Write();
    myfile->cd();
  }

  myfile->Write();
  myfile->Close();

}


void SortData(const char *sfile){

  FILE *inp = fopen(sfile, "rb");
  if(inp==NULL){
    printf("ERROR: couldn't open file: %s\n",sfile);
    exit(-1);
  }
  printf("File %s opened\n", sfile);

  //advertise format compatibility
  uint64_t smolCompat = 0;
  smolCompat |= (uint64_t)(1ULL << HPGE_ONLY);
  smolCompat |= (uint64_t)(1ULL << HPGE_ONLY_WITH_PILEUP_CTRS);
  smolCompat |= (uint64_t)(1ULL << YIELD_STATION);
  
  uint64_t sentries = 0U;
  fread(&sentries,sizeof(uint64_t),1,inp);
  smolVersion = (uint64_t)(sentries >> 48);

  if(checkSMOLCompat(smolCompat, smolVersion)==0){
    fclose(inp);
    exit(-1);
  }

  InitialiseHistsIfNeeded();

  if(smolVersion == HPGE_ONLY_WITH_PILEUP_CTRS){
    uint64_t pileupCtrs[16];
    fread(&pileupCtrs,sizeof(pileupCtrs),1,inp);
    printf("\nNumber of hits of each pileup type:\n");
    uint64_t totalHits = 0;
    for(uint8_t i=0; i<16; i++){
      printf("Pileup type %2u: %Lu\n",i,pileupCtrs[i]);
      totalHits += pileupCtrs[i];
    }
    printf("Total hits:     %Lu\n",totalHits);
    if(totalHits > 0){
      long double frac = (long double)(pileupCtrs[1])/((long double)(totalHits));
      printf("Fraction of hits with type 1 (no pileup): %Lf\n",frac);
    }
  }
  sentries &= 0xFFFFFFFFFFFF; // only first 48 bits specify number of events
  sorted_evt sortedEvt;
  
  uint8_t footerVal;

  printf("\nSorting events...\n");
  for(uint64_t jentry = 0; jentry < sentries; jentry++){

    //read event
    if(readSMOLEvent(inp,smolVersion,&sortedEvt)==0){
      printf("ERROR: bad event data in entry %u.\n",jentry);
      exit(-1);
    }

    hpgeMult->Fill(sortedEvt.header.numHPGeHits);
    
    for(int hpgeHitInd = 0; hpgeHitInd < sortedEvt.header.numHPGeHits; hpgeHitInd++){
      if(sortedEvt.hpgeHit[hpgeHitInd].energy > MIN_HPGE_EAB){
        hpgeE->Fill(sortedEvt.hpgeHit[hpgeHitInd].energy);
        hpgeE_hpgeT->Fill(sortedEvt.hpgeHit[hpgeHitInd].energy,sortedEvt.hpgeHit[hpgeHitInd].timeNs*1.0E-9);
        if(smolVersion == YIELD_STATION){
          hpgeE_hpgeT_ms->Fill(sortedEvt.hpgeHit[hpgeHitInd].energy,sortedEvt.hpgeHit[hpgeHitInd].timeNs*1.0E-9);
          hpgeE_hpgeT_s->Fill(sortedEvt.hpgeHit[hpgeHitInd].energy,sortedEvt.hpgeHit[hpgeHitInd].timeNs*1.0E-9);
          hpgeE_hpgeT_min->Fill(sortedEvt.hpgeHit[hpgeHitInd].energy,sortedEvt.hpgeHit[hpgeHitInd].timeNs*1.0E-9);
        }
        if((smolVersion == HPGE_ONLY)||(smolVersion == HPGE_ONLY_WITH_PILEUP_CTRS)){
          hpgeE_ANum->Fill(sortedEvt.hpgeHit[hpgeHitInd].chan & 63U, sortedEvt.hpgeHit[hpgeHitInd].energy);
        }
      }
    }

    //yield station PIN diode(s)
    if(smolVersion == YIELD_STATION){
      pinMult->Fill(sortedEvt.header.numPINHits);
      for(int pinHitInd = 0; pinHitInd < sortedEvt.header.numPINHits; pinHitInd++){
        pinE->Fill(sortedEvt.pinHit[pinHitInd].energy);
        pinE_pinCh->Fill(sortedEvt.pinHit[pinHitInd].energy,sortedEvt.pinHit[pinHitInd].chan);
        pinE_pinT_ms->Fill(sortedEvt.pinHit[pinHitInd].energy,sortedEvt.pinHit[pinHitInd].timeNs*1.0E-9);
        pinE_pinT_s->Fill(sortedEvt.pinHit[pinHitInd].energy,sortedEvt.pinHit[pinHitInd].timeNs*1.0E-9);
      }
    }
    

    //evaluate non-addback timing conditions
    if((smolVersion == HPGE_ONLY)||(smolVersion == HPGE_ONLY_WITH_PILEUP_CTRS)){
      uint8_t sameEvtCtr = 0;
      for(int hpgeHitInd = 0; hpgeHitInd < sortedEvt.header.numHPGeHits; hpgeHitInd++){

        if(sortedEvt.hpgeHit[hpgeHitInd].energy > MIN_HPGE_EAB){

          //TIG-TIG timing, position, and energy
          for(int hpgeHitInd2 = hpgeHitInd+1; hpgeHitInd2 < sortedEvt.header.numHPGeHits; hpgeHitInd2++){
            if(sortedEvt.hpgeHit[hpgeHitInd2].energy > MIN_HPGE_EAB){
              Double_t tDiff = sortedEvt.hpgeHit[hpgeHitInd2].timeNs - sortedEvt.hpgeHit[hpgeHitInd].timeNs;
              Int_t tDiffTS = (Int_t)(sortedEvt.hpgeHit[hpgeHitInd2].tsDiff) - (Int_t)(sortedEvt.hpgeHit[hpgeHitInd].tsDiff);
              /*if(tDiff >= 0.0f && tDiff <= 1.0f){
                sameEvtCtr++;
                if(sameEvtCtr > 2){
                  printf("tDiff: %f, event %li hits %i and %i\n",tDiff,jentry,hpgeHitInd,hpgeHitInd2);
                  for(int hpgeHitInd3 = 0; hpgeHitInd3 < sortedEvt.header.numHPGeHits; hpgeHitInd3++){
                    printf(" hit %i - time: %f, evt time: %f offset: %f, energy: %f, core: %u\n",hpgeHitInd3,sortedEvt.hpgeHit[hpgeHitInd3].timeNs,sortedEvt.header.evtTimeNs,sortedEvt.hpgeHit[hpgeHitInd3].timeOffsetNs,sortedEvt.hpgeHit[hpgeHitInd3].energy,sortedEvt.hpgeHit[hpgeHitInd3].chan & 63U);
                    if(sortedEvt.hpgeHit[hpgeHitInd3].timeNs > 1.0E19){
                      getc(stdin);
                    }
                  }
                }
              }*/
              
              hpgeT_hpgeT_le->Fill(tDiffTS);
              hpgeT_hpgeT->Fill(tDiff);
              hpgeT_hpgeT_le_pos->Fill(sortedEvt.hpgeHit[hpgeHitInd].chan & 63U,tDiffTS);
              hpgeT_hpgeT_pos->Fill(sortedEvt.hpgeHit[hpgeHitInd].chan & 63U,tDiff);
              hpgeE_hpgeE->Fill(sortedEvt.hpgeHit[hpgeHitInd].energy,sortedEvt.hpgeHit[hpgeHitInd2].energy);
              hpgeE_hpgeE->Fill(sortedEvt.hpgeHit[hpgeHitInd2].energy,sortedEvt.hpgeHit[hpgeHitInd].energy); //symmetrized
              hpgePos_hpgePos->Fill(sortedEvt.hpgeHit[hpgeHitInd].chan & 63U,sortedEvt.hpgeHit[hpgeHitInd2].chan & 63U);
              if(fabs(sortedEvt.hpgeHit[hpgeHitInd2].energy - sortedEvt.hpgeHit[hpgeHitInd].energy) < 0.1){
                hpgePos_hpgePos_lowEDiff->Fill(sortedEvt.hpgeHit[hpgeHitInd].chan & 63U,sortedEvt.hpgeHit[hpgeHitInd2].chan & 63U);
              }
              if((!(sortedEvt.hpgeHit[hpgeHitInd].chan & ((uint8_t)(1) << 7)))&&(!(sortedEvt.hpgeHit[hpgeHitInd2].chan & ((uint8_t)(1) << 7)))){
                hpgeT_hpgeT_le_pos_nopileup->Fill(sortedEvt.hpgeHit[hpgeHitInd].chan & 63U,tDiffTS);
                hpgeT_hpgeT_pos_nopileup->Fill(sortedEvt.hpgeHit[hpgeHitInd].chan & 63U,tDiff);
              }
              hpgeT_hpgeT_EDiff->Fill(tDiff,sortedEvt.hpgeHit[hpgeHitInd2].energy - sortedEvt.hpgeHit[hpgeHitInd].energy);
              hpgeT_hpgeT_hpgeE->Fill(tDiff,sortedEvt.hpgeHit[hpgeHitInd].energy);
              hpgeT_hpgeT_hpgeE->Fill(tDiff,sortedEvt.hpgeHit[hpgeHitInd2].energy);
              hpgeT_hpgeT_hpgeTotalE->Fill(tDiff,sortedEvt.hpgeHit[hpgeHitInd].energy + sortedEvt.hpgeHit[hpgeHitInd2].energy);
              hpgeT_hpgeT_le_hpgeE->Fill(tDiffTS,sortedEvt.hpgeHit[hpgeHitInd].energy);
              hpgeT_hpgeT_le_hpgeE->Fill(tDiffTS,sortedEvt.hpgeHit[hpgeHitInd2].energy);
              hpgeT_hpgeT_le_hpgeTotalE->Fill(tDiffTS,sortedEvt.hpgeHit[hpgeHitInd].energy + sortedEvt.hpgeHit[hpgeHitInd2].energy);
              if((sortedEvt.hpgeHit[hpgeHitInd].chan & ((uint8_t)1 << 6)) && (sortedEvt.hpgeHit[hpgeHitInd2].chan & ((uint8_t)1 << 6))){
                hpgeT_hpgeT_hpgeE_2CFDfail->Fill(tDiff,sortedEvt.hpgeHit[hpgeHitInd].energy);
                hpgeT_hpgeT_hpgeE_2CFDfail->Fill(tDiff,sortedEvt.hpgeHit[hpgeHitInd2].energy);
                hpgeT_hpgeT_pos_2CFDfail->Fill(sortedEvt.hpgeHit[hpgeHitInd].chan & 63U,tDiff);
              }else if((sortedEvt.hpgeHit[hpgeHitInd].chan & ((uint8_t)1 << 6)) || (sortedEvt.hpgeHit[hpgeHitInd2].chan & ((uint8_t)1 << 6))){
                hpgeT_hpgeT_hpgeE_1CFDfail->Fill(tDiff,sortedEvt.hpgeHit[hpgeHitInd].energy);
                hpgeT_hpgeT_hpgeE_1CFDfail->Fill(tDiff,sortedEvt.hpgeHit[hpgeHitInd2].energy);
                hpgeT_hpgeT_pos_1CFDfail->Fill(sortedEvt.hpgeHit[hpgeHitInd].chan & 63U,tDiff);
              }else{
                hpgeT_hpgeT_hpgeE_NoCFDfail->Fill(tDiff,sortedEvt.hpgeHit[hpgeHitInd].energy);
                hpgeT_hpgeT_hpgeE_NoCFDfail->Fill(tDiff,sortedEvt.hpgeHit[hpgeHitInd2].energy);
                hpgeT_hpgeT_pos_NoCFDfail->Fill(sortedEvt.hpgeHit[hpgeHitInd].chan & 63U,tDiff);
              }
              if((tDiff >= hpgehpgeTGate[0])&&(tDiff <= hpgehpgeTGate[1])){
                hpgeT_hpgeT_tsep->Fill(tDiff);
                hpgeE_hpgeE_tsep->Fill(sortedEvt.hpgeHit[hpgeHitInd].energy,sortedEvt.hpgeHit[hpgeHitInd2].energy);
                hpgeE_hpgeE_tsep->Fill(sortedEvt.hpgeHit[hpgeHitInd2].energy,sortedEvt.hpgeHit[hpgeHitInd].energy); //symmetrized
                if(sortedEvt.header.numHPGeHits == 2){
                  hpgeT_hpgeT_tsepmult2->Fill(tDiff);
                  hpgeE_hpgeE_tsepmult2->Fill(sortedEvt.hpgeHit[hpgeHitInd].energy,sortedEvt.hpgeHit[hpgeHitInd2].energy);
                  hpgeE_hpgeE_tsepmult2->Fill(sortedEvt.hpgeHit[hpgeHitInd2].energy,sortedEvt.hpgeHit[hpgeHitInd].energy); //symmetrized
                }
              }
              if((tDiffTS >= hpgehpgeTSGate[0])&&(tDiffTS <= hpgehpgeTSGate[1])){
                hpgeT_hpgeT_tsep_ts->Fill(tDiffTS);
              }
              
              if((tDiff >= hpgehpgeTRandGate[0])&&(tDiff <= hpgehpgeTRandGate[1])){
                hpgeT_hpgeT_tseprand->Fill(tDiff);
                hpgeE_hpgeE_tseprand->Fill(sortedEvt.hpgeHit[hpgeHitInd].energy,sortedEvt.hpgeHit[hpgeHitInd2].energy);
                hpgeE_hpgeE_tseprand->Fill(sortedEvt.hpgeHit[hpgeHitInd2].energy,sortedEvt.hpgeHit[hpgeHitInd].energy); //symmetrized
              }
            }
          }
        }
      }
    }

    //evaluate HPGe-scintillator timing
    if(smolVersion == YIELD_STATION){
      for(int hpgeHitInd = 0; hpgeHitInd < sortedEvt.header.numHPGeHits; hpgeHitInd++){
        for(int scintHitInd = 0; scintHitInd < sortedEvt.header.numScintHits; scintHitInd++){
          ys_hpgeT_scintT_hpgeE->Fill(sortedEvt.hpgeHit[hpgeHitInd].energy,sortedEvt.scintHit[scintHitInd].timeNs - sortedEvt.hpgeHit[hpgeHitInd].timeNs);
        }
      }
      
    }

    if(jentry % 9713 == 0)
      printf("Entry %u of %u, %f%% complete\r", jentry, sentries, 100.0 * jentry / sentries);
  }

  printf("Entry %u of %u, 100%% complete\n", sentries, sentries);

  fclose(inp);
}
int main(int argc, char **argv)
{

  const char *sfile;
  const char *outfile;
  printf("Starting SortDiagnosticsSMOL\n");

  if (argc == 1){
    printf("Code sorts several diagnostic ROOT histograms for a SMOL data file.\n");
    printf("Arguments: SortDiagnosticsSMOL smol_file output_ROOT_file\n");
    printf("  *smol_file* can be a single SMOL tree (extension .smol), or a list of SMOL trees (extension .list, one filepath per line).\n");
    printf("  Default values will be used if arguments (other than SMOL file) are omitted.\n");
    return 0;
  }else if(argc == 2){
    sfile = argv[1];
    outfile = "Histograms.root";
  }else if(argc == 3){
    sfile = argv[1];
    outfile = argv[2];
  }else{
    printf("ERROR: too many arguments!\nArguments: SortDiagnosticsSMOL smol_file output_file\n");
    return 0;
  }

  //theApp=new TApplication("App", &argc, argv);
  histsInitialized = 0;
  smolVersion = 10000; //set to an invalid version number for now

  const char *dot = strrchr(sfile, '.'); //get the file extension
  if(dot==NULL){
    printf("ERROR: couldn't get SMOL tree or list file name.\n");
    return 0;
  }

  uint64_t numSepEvts = 0U;
  if(strcmp(dot + 1, "smol") == 0){
    printf("SMOL tree: %s\nOutput file: %s\n", sfile, outfile);
    SortData(sfile);
  }else if(strcmp(dot + 1, "list") == 0){
    printf("SMOL tree list: %s\nOutput file: %s\n", sfile, outfile);
    
    FILE *listfile;
    char str[256];

    if((listfile=fopen(sfile,"r"))==NULL){
      printf("ERROR: Cannot open the list file: %s\n",sfile);
      return 0;
    }else{
      while(!(feof(listfile))){//go until the end of file is reached
        if(fgets(str,256,listfile)!=NULL){ //get an entire line
          str[strcspn(str, "\r\n")] = 0;//strips newline characters from the string
          SortData(str);
        }
      }
    }
  }else{
    printf("ERROR: improper file extension for SMOL tree or list (should be .smol or .list).\n");
    return 0;
  }

  WriteData(outfile);

  return 0;
}
