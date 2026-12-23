#ifndef SortDiagnosticsS_h
#define SortDiagnosticsS_h

#include <iostream>
#include <iomanip>
#include <math.h>
#include "TH1.h"
#include "TH2.h"
#include "TFile.h"
#include "TDirectory.h"
#include "TList.h"

#include "TCanvas.h"
#include "TApplication.h"

#include "smol-format.h"
#include <stdint.h> //allows uint8_t and similiar types

using namespace std;

TApplication *theApp;

TList *hpgeList, *pinList, *timingList, *hpgehpgeList;
TList *tiphpgeList;

//Raw HPGe
TH1D *hpgeE;
TH2D *hpgeE_hpgeT, *hpgeE_hpgeT_ms, *hpgeE_hpgeT_s, *hpgeE_hpgeT_min;
TH2D *hpgeE_ANum;
TH1D *hpgeMult;

//Raw PIN diode (yield station)
TH1D *pinE;
TH2D *pinE_pinCh;
TH2D *pinE_pinT_ms, *pinE_pinT_s;
TH1D *pinMult;

//Timing
TH1D *hpgeT_hpgeT_le;
TH1D *hpgeT_hpgeT;
TH1D *hpgeT_hpgeT_tsep, *hpgeT_hpgeT_tsep_ts;
TH1D *hpgeT_hpgeT_tsepmult2;
TH1D *hpgeT_hpgeT_tseprand;
TH2D *hpgeT_hpgeT_EDiff, *hpgeT_hpgeT_hpgeE, *hpgeT_hpgeT_hpgeE_NoCFDfail, *hpgeT_hpgeT_hpgeE_1CFDfail, *hpgeT_hpgeT_hpgeE_2CFDfail, *hpgeT_hpgeT_hpgeTotalE;
TH2D *hpgeT_hpgeT_le_hpgeE, *hpgeT_hpgeT_le_hpgeTotalE;
TH2D *hpgeT_hpgeT_le_pos, *hpgeT_hpgeT_pos, *hpgeT_hpgeT_pos_NoCFDfail, *hpgeT_hpgeT_pos_1CFDfail, *hpgeT_hpgeT_pos_2CFDfail;
TH2D *hpgeT_hpgeT_le_pos_nopileup, *hpgeT_hpgeT_pos_nopileup;
TH2D *ys_hpgeT_scintT_hpgeE;

//HPGe-HPGe
TH2I *hpgePos_hpgePos, *hpgePos_hpgePos_lowEDiff;
TH2D *hpgeE_hpgeE;
TH2D *hpgeE_hpgeE_tsep;
TH2D *hpgeE_hpgeE_tsepmult2;
TH2D *hpgeE_hpgeE_tseprand;

uint64_t smolVersion = 0;
uint8_t histsInitialized = 0;

#endif

void InitialiseHistsIfNeeded(){

  if(histsInitialized){
    return; //already initialized
  }

  if((smolVersion == HPGE_ONLY)||(smolVersion == HPGE_ONLY_WITH_PILEUP_CTRS)){
    
    printf("Creating lists...\n");
    hpgeList = new TList;
    timingList = new TList;
    hpgehpgeList = new TList;

    printf("Creating histograms...\n");
    //histogram names shouldn't use spaces, to aid GRSISort-based analysis
    //Raw HPGe Spectra
    hpgeE = new TH1D("HPGe_Energy", "HPGe Energy (non-addback)", 16384, 0, 8192);
    hpgeE->GetXaxis()->SetTitle("E_{#gamma} (keV)");
    hpgeE->GetYaxis()->SetTitle("Counts");
    hpgeList->Add(hpgeE);
    hpgeE_hpgeT = new TH2D("HPGe_Energy_vs_time", "HPGe Energy vs. time", 4096, 0, 4096, 2048, 0, 64);
    hpgeE_hpgeT->GetXaxis()->SetTitle("E_{#gamma} (keV)");
    hpgeE_hpgeT->GetYaxis()->SetTitle("time (s)");
    hpgeList->Add(hpgeE_hpgeT);
    hpgeE_ANum = new TH2D("HPGe_Energy_vs_Array_Number", "HPGe Energy vs. Array Number", 64, 0, 64, 8192, 0, 8192);
    hpgeE->GetXaxis()->SetTitle("HPGe array channel number");
    hpgeE->GetYaxis()->SetTitle("E_{#gamma} (keV)");
    hpgeList->Add(hpgeE_ANum);
    hpgeMult = new TH1D("hpgeMult", "HPGe multiplicity (non-addback)", 64, 0, 64);
    hpgeMult->GetXaxis()->SetTitle("HPGe multiplicity");
    hpgeMult->GetYaxis()->SetTitle("Counts");
    hpgeList->Add(hpgeMult);

    //Timing spectra
    hpgeT_hpgeT_le = new TH1D("HPGe_HPGe_tstime","HPGe - HPGe leading edge (timestamp) time",512,-256,256); 
    hpgeT_hpgeT_le->GetXaxis()->SetTitle("t_{HPGe} - t_{HPGe} (timestamp units)");
    timingList->Add(hpgeT_hpgeT_le);
    hpgeT_hpgeT = new TH1D("HPGe_HPGe_time","HPGe - HPGe time",4096,-2048,2048); 
    hpgeT_hpgeT->GetXaxis()->SetTitle("t_{HPGe} - t_{HPGe} (ns)");
    timingList->Add(hpgeT_hpgeT);
    hpgeT_hpgeT_tsep = new TH1D("HPGe_HPGe_time_tsep","HPGe - HPGe time, time separated",4096,-2048,2048); 
    hpgeT_hpgeT_tsep->GetXaxis()->SetTitle("t_{HPGe} - t_{HPGe} (ns)");
    timingList->Add(hpgeT_hpgeT_tsep);
    hpgeT_hpgeT_tsepmult2 = new TH1D("HPGe_HPGe_time_tsepmult2","HPGe - HPGe time, time separated multiplicity 2",4096,-2048,2048); 
    hpgeT_hpgeT_tsepmult2->GetXaxis()->SetTitle("t_{HPGe} - t_{HPGe} (ns)");
    timingList->Add(hpgeT_hpgeT_tsepmult2);
    hpgeT_hpgeT_tseprand = new TH1D("HPGe_HPGe_time_tseprand","HPGe - HPGe time, time-random separated",4096,-2048,2048); 
    hpgeT_hpgeT_tseprand->GetXaxis()->SetTitle("t_{HPGe} - t_{HPGe} (ns)");
    timingList->Add(hpgeT_hpgeT_tseprand);
    hpgeT_hpgeT_tsep_ts = new TH1D("HPGe_HPGe_time_tsep_ts","HPGe - HPGe leading edge (timestamp) time, time separated",512,-256,256); 
    hpgeT_hpgeT_tsep_ts->GetXaxis()->SetTitle("t_{HPGe} - t_{HPGe} (timestamp units)");
    timingList->Add(hpgeT_hpgeT_tsep_ts);
    hpgeT_hpgeT_EDiff = new TH2D("HPGe_HPGe_time_vs_e_diff", "HPGe - HPGe time vs. energy difference", 4096, -2048, 2048, 4096, -256, 256);
    hpgeT_hpgeT_EDiff->GetXaxis()->SetTitle("t_{HPGe} - t_{HPGe} (ns)");
    hpgeT_hpgeT_EDiff->GetYaxis()->SetTitle("E_{#gamma 2} - E_{#gamma 1} (keV)");
    timingList->Add(hpgeT_hpgeT_EDiff);
    hpgeT_hpgeT_hpgeE = new TH2D("HPGe_HPGe_time_vs_energy", "HPGe - HPGe time vs. energy", 4096, -2048, 2048, 4096, 0, 8192);
    hpgeT_hpgeT_hpgeE->GetXaxis()->SetTitle("t_{HPGe} - t_{HPGe} (ns)");
    hpgeT_hpgeT_hpgeE->GetYaxis()->SetTitle("E_{#gamma} (keV)");
    timingList->Add(hpgeT_hpgeT_hpgeE);
    hpgeT_hpgeT_hpgeE_NoCFDfail = new TH2D("HPGe_HPGe_time_vs_energy_NoCFDfail", "HPGe - HPGe time vs. energy (no CFD fail)", 4096, -2048, 2048, 2048, 0, 4096);
    hpgeT_hpgeT_hpgeE_NoCFDfail->GetXaxis()->SetTitle("t_{HPGe} - t_{HPGe} (ns)");
    hpgeT_hpgeT_hpgeE_NoCFDfail->GetYaxis()->SetTitle("E_{#gamma} (keV)");
    timingList->Add(hpgeT_hpgeT_hpgeE_NoCFDfail);
    hpgeT_hpgeT_hpgeE_1CFDfail = new TH2D("HPGe_HPGe_time_vs_energy_1CFDfail", "HPGe - HPGe time vs. energy (1 CFD fail hit)", 4096, -2048, 2048, 2048, 0, 4096);
    hpgeT_hpgeT_hpgeE_1CFDfail->GetXaxis()->SetTitle("t_{HPGe} - t_{HPGe} (ns)");
    hpgeT_hpgeT_hpgeE_1CFDfail->GetYaxis()->SetTitle("E_{#gamma} (keV)");
    timingList->Add(hpgeT_hpgeT_hpgeE_1CFDfail);
    hpgeT_hpgeT_hpgeE_2CFDfail = new TH2D("HPGe_HPGe_time_vs_energy_2CFDfail", "HPGe - HPGe time vs. energy (2 CFD fail hits)", 4096, -2048, 2048, 2048, 0, 4096);
    hpgeT_hpgeT_hpgeE_2CFDfail->GetXaxis()->SetTitle("t_{HPGe} - t_{HPGe} (ns)");
    hpgeT_hpgeT_hpgeE_2CFDfail->GetYaxis()->SetTitle("E_{#gamma} (keV)");
    timingList->Add(hpgeT_hpgeT_hpgeE_2CFDfail);
    hpgeT_hpgeT_hpgeTotalE = new TH2D("HPGe_HPGe_time_vs_total_energy", "HPGe - HPGe time vs. total energy", 4096, -2048, 2048, 4096, 0, 8192);
    hpgeT_hpgeT_hpgeTotalE->GetXaxis()->SetTitle("t_{HPGe} - t_{HPGe} (ns)");
    hpgeT_hpgeT_hpgeTotalE->GetYaxis()->SetTitle("E_{#gamma 1} + E_{#gamma 2} (keV)");
    timingList->Add(hpgeT_hpgeT_hpgeTotalE);
    hpgeT_hpgeT_le_pos = new TH2D("HPGe_HPGe_tstime_vs_pos", "HPGe - HPGe leading edge (timestamp) time vs. array position", 64, 0, 64, 512, -256, 256);
    hpgeT_hpgeT_le_pos->GetXaxis()->SetTitle("Array position of first gamma");
    hpgeT_hpgeT_le_pos->GetYaxis()->SetTitle("t_{HPGe} - t_{HPGe} (timestamp units)");
    timingList->Add(hpgeT_hpgeT_le_pos);
    hpgeT_hpgeT_le_hpgeE = new TH2D("HPGe_HPGe_tstime_vs_energy", "HPGe - HPGe leading edge (timestamp) time vs. energy", 512, -256, 256, 4096, 0, 8192);
    hpgeT_hpgeT_le_hpgeE->GetXaxis()->SetTitle("t_{HPGe} - t_{HPGe} (timestamp units)");
    hpgeT_hpgeT_le_hpgeE->GetYaxis()->SetTitle("E_{#gamma} (keV)");
    timingList->Add(hpgeT_hpgeT_le_hpgeE);
    hpgeT_hpgeT_le_hpgeTotalE = new TH2D("HPGe_HPGe_tstime_vs_total_energy", "HPGe - HPGe leading edge (timestamp) time vs. total energy", 512, -256, 256, 4096, 0, 8192);
    hpgeT_hpgeT_le_hpgeTotalE->GetXaxis()->SetTitle("t_{HPGe} - t_{HPGe} (timestamp units)");
    hpgeT_hpgeT_le_hpgeTotalE->GetYaxis()->SetTitle("E_{#gamma 1} + E_{#gamma 2} (keV)");
    timingList->Add(hpgeT_hpgeT_le_hpgeTotalE);
    hpgeT_hpgeT_pos = new TH2D("HPGe_HPGe_time_vs_pos", "HPGe - HPGe time vs. array position", 64, 0, 64, 4096, -2048, 2048);
    hpgeT_hpgeT_pos->GetXaxis()->SetTitle("Array position of first gamma");
    hpgeT_hpgeT_pos->GetYaxis()->SetTitle("t_{HPGe} - t_{HPGe} (ns)");
    timingList->Add(hpgeT_hpgeT_pos);
    hpgeT_hpgeT_pos_NoCFDfail = new TH2D("HPGe_HPGe_time_vs_pos_NoCFDfail", "HPGe - HPGe time vs. array position (no CFD fail)", 64, 0, 64, 4096, -2048, 2048);
    hpgeT_hpgeT_pos_NoCFDfail->GetXaxis()->SetTitle("Array position of first gamma");
    hpgeT_hpgeT_pos_NoCFDfail->GetYaxis()->SetTitle("t_{HPGe} - t_{HPGe} (ns)");
    timingList->Add(hpgeT_hpgeT_pos_NoCFDfail);
    hpgeT_hpgeT_pos_1CFDfail = new TH2D("HPGe_HPGe_time_vs_pos_1CFDfail", "HPGe - HPGe time vs. array position (1 CFD fail hit)", 64, 0, 64, 4096, -2048, 2048);
    hpgeT_hpgeT_pos_1CFDfail->GetXaxis()->SetTitle("Array position of first gamma");
    hpgeT_hpgeT_pos_1CFDfail->GetYaxis()->SetTitle("t_{HPGe} - t_{HPGe} (ns)");
    timingList->Add(hpgeT_hpgeT_pos_1CFDfail);
    hpgeT_hpgeT_pos_2CFDfail = new TH2D("HPGe_HPGe_time_vs_pos_2CFDfail", "HPGe - HPGe time vs. array position (2 CFD fail hits)", 64, 0, 64, 4096, -2048, 2048);
    hpgeT_hpgeT_pos_2CFDfail->GetXaxis()->SetTitle("Array position of first gamma");
    hpgeT_hpgeT_pos_2CFDfail->GetYaxis()->SetTitle("t_{HPGe} - t_{HPGe} (ns)");
    timingList->Add(hpgeT_hpgeT_pos_2CFDfail);
    hpgeT_hpgeT_le_pos_nopileup = new TH2D("HPGe_HPGe_tstime_vs_pos_nopileup", "HPGe - HPGe leading edge (timestamp) time vs. array position (no pileup)", 64, 0, 64, 512, -256, 256);
    hpgeT_hpgeT_le_pos_nopileup->GetXaxis()->SetTitle("Array position of first gamma");
    hpgeT_hpgeT_le_pos_nopileup->GetYaxis()->SetTitle("t_{HPGe} - t_{HPGe} (timestamp units)");
    timingList->Add(hpgeT_hpgeT_le_pos_nopileup);
    hpgeT_hpgeT_pos_nopileup = new TH2D("HPGe_HPGe_time_vs_pos_nopileup", "HPGe - HPGe time vs. array position (no pileup)", 64, 0, 64, 4096, -2048, 2048);
    hpgeT_hpgeT_pos_nopileup->GetXaxis()->SetTitle("Array position of first gamma");
    hpgeT_hpgeT_pos_nopileup->GetYaxis()->SetTitle("t_{HPGe} - t_{HPGe} (ns)");
    timingList->Add(hpgeT_hpgeT_pos_nopileup);

    //HPGe-HPGe
    hpgePos_hpgePos = new TH2I("HPGe_HPGe_position", "HPGe-HPGe position", 64, 0, 64, 64, 0, 64);
    hpgePos_hpgePos->GetXaxis()->SetTitle("HPGe position 1");
    hpgePos_hpgePos->GetYaxis()->SetTitle("HPGe position 2");
    hpgehpgeList->Add(hpgePos_hpgePos);
    hpgePos_hpgePos_lowEDiff = new TH2I("HPGe_HPGe_position_lowEDiff", "HPGe-HPGe position, Ediff < 0.1 keV", 64, 0, 64, 64, 0, 64);
    hpgePos_hpgePos_lowEDiff->GetXaxis()->SetTitle("HPGe position 1");
    hpgePos_hpgePos_lowEDiff->GetYaxis()->SetTitle("HPGe position 2");
    hpgehpgeList->Add(hpgePos_hpgePos_lowEDiff);
    hpgeE_hpgeE = new TH2D("HPGe_Gamma_Gamma", "HPGe Gamma-Gamma", 8192, 0, 4096, 8192, 0, 4096);
    hpgeE_hpgeE->GetXaxis()->SetTitle("E_{#gamma 1} (keV)");
    hpgeE_hpgeE->GetYaxis()->SetTitle("E_{#gamma 2} (keV)");
    hpgehpgeList->Add(hpgeE_hpgeE);
    hpgeE_hpgeE_tsep = new TH2D("HPGe_Gamma_Gamma_tsep", "HPGe Gamma-Gamma time separated", 8192, 0, 4096, 8192, 0, 4096);
    hpgeE_hpgeE_tsep->GetXaxis()->SetTitle("E_{#gamma 1} (keV)");
    hpgeE_hpgeE_tsep->GetYaxis()->SetTitle("E_{#gamma 2} (keV)");
    hpgehpgeList->Add(hpgeE_hpgeE_tsep);
    hpgeE_hpgeE_tsepmult2 = new TH2D("HPGe_Gamma_Gamma_tsepmult2", "HPGe Gamma-Gamma time separated multiplicity 2", 8192, 0, 4096, 8192, 0, 4096);
    hpgeE_hpgeE_tsepmult2->GetXaxis()->SetTitle("E_{#gamma 1} (keV)");
    hpgeE_hpgeE_tsepmult2->GetYaxis()->SetTitle("E_{#gamma 2} (keV)");
    hpgehpgeList->Add(hpgeE_hpgeE_tsepmult2);
    hpgeE_hpgeE_tseprand = new TH2D("HPGe_Gamma_Gamma_tseprand", "HPGe Gamma-Gamma time-random separated", 8192, 0, 4096, 8192, 0, 4096);
    hpgeE_hpgeE_tseprand->GetXaxis()->SetTitle("E_{#gamma 1} (keV)");
    hpgeE_hpgeE_tseprand->GetYaxis()->SetTitle("E_{#gamma 2} (keV)");
    hpgehpgeList->Add(hpgeE_hpgeE_tseprand);
  }else if(smolVersion == YIELD_STATION){
    printf("Creating lists...\n");
    hpgeList = new TList;
    pinList = new TList;
    timingList = new TList;

    printf("Creating histograms...\n");
    //histogram names shouldn't use spaces, to aid GRSISort-based analysis
    //Raw HPGe Spectra
    hpgeE = new TH1D("HPGe_Energy", "HPGe energy (non-addback)", 16384, 0, 8192);
    hpgeE->GetXaxis()->SetTitle("E_{#gamma} (keV)");
    hpgeE->GetYaxis()->SetTitle("Counts");
    hpgeList->Add(hpgeE);
    hpgeE_hpgeT = new TH2D("HPGe_Energy_vs_time", "HPGe energy vs. time", 4096, 0, 4096, 2048, 0, 512);
    hpgeE_hpgeT->GetXaxis()->SetTitle("E_{#gamma} (keV)");
    hpgeE_hpgeT->GetYaxis()->SetTitle("time (s)");
    hpgeList->Add(hpgeE_hpgeT);
    hpgeE_hpgeT_ms = new TH2D("HPGe_Energy_vs_time_ms", "HPGe energy vs. time (millisecond scale)", 4096, 0, 4096, 2048, 0, 2);
    hpgeE_hpgeT_ms->GetXaxis()->SetTitle("E_{#gamma} (keV)");
    hpgeE_hpgeT_ms->GetYaxis()->SetTitle("time (s)");
    hpgeList->Add(hpgeE_hpgeT_ms);
    hpgeE_hpgeT_s = new TH2D("HPGe_Energy_vs_time_s", "HPGe energy vs. time (second scale)", 4096, 0, 4096, 2048, 0, 600);
    hpgeE_hpgeT_s->GetXaxis()->SetTitle("E_{#gamma} (keV)");
    hpgeE_hpgeT_s->GetYaxis()->SetTitle("time (s)");
    hpgeList->Add(hpgeE_hpgeT_s);
    hpgeE_hpgeT_min = new TH2D("HPGe_Energy_vs_time_min", "HPGe energy vs. time (minute scale)", 4096, 0, 4096, 2048, 0, 7200);
    hpgeE_hpgeT_min->GetXaxis()->SetTitle("E_{#gamma} (keV)");
    hpgeE_hpgeT_min->GetYaxis()->SetTitle("time (s)");
    hpgeList->Add(hpgeE_hpgeT_min);
    hpgeMult = new TH1D("hpgeMult", "HPGe multiplicity (non-addback)", 64, 0, 64);
    hpgeMult->GetXaxis()->SetTitle("HPGe multiplicity");
    hpgeMult->GetYaxis()->SetTitle("Counts");
    hpgeList->Add(hpgeMult);

    //PIN diode spectra
    pinE = new TH1D("PIN_Energy", "PIN diode energy", 16384, 0, 8192);
    pinE->GetXaxis()->SetTitle("E (keV)");
    pinE->GetYaxis()->SetTitle("Counts");
    pinList->Add(pinE);
    pinE_pinCh = new TH2D("PIN_Energy_vs_channel", "Pin diode energy vs. time (second scale)", 4096, 0, 4096, 32, 0, 32);
    pinE_pinCh->GetXaxis()->SetTitle("E_{#gamma} (keV)");
    pinE_pinCh->GetYaxis()->SetTitle("PIN diode channel");
    pinList->Add(pinE_pinCh);
    pinE_pinT_ms = new TH2D("PIN_Energy_vs_time_ms", "Pin diode energy vs. time (millisecond scale)", 4096, 0, 4096, 2048, 0, 2);
    pinE_pinT_ms->GetXaxis()->SetTitle("E_{#gamma} (keV)");
    pinE_pinT_ms->GetYaxis()->SetTitle("time (s)");
    pinList->Add(pinE_pinT_ms);
    pinE_pinT_s = new TH2D("PIN_Energy_vs_time_s", "Pin diode energy vs. time (second scale)", 4096, 0, 4096, 2048, 0, 600);
    pinE_pinT_s->GetXaxis()->SetTitle("E_{#gamma} (keV)");
    pinE_pinT_s->GetYaxis()->SetTitle("time (s)");
    pinList->Add(pinE_pinT_s);
    pinMult = new TH1D("pinMult", "PIN diode multiplicity", 64, 0, 64);
    pinMult->GetXaxis()->SetTitle("PIN diode multiplicity");
    pinMult->GetYaxis()->SetTitle("Counts");
    pinList->Add(pinMult);

    //Timing spectra
    ys_hpgeT_scintT_hpgeE = new TH2D("HPGe_scint_time_vs_HPGe_energy", "HPGe-scintillator time vs. HPGe energy", 2048, 0, 4096, 64, 0, 4096);
    ys_hpgeT_scintT_hpgeE->GetXaxis()->SetTitle("E_{#gamma} (keV)");
    ys_hpgeT_scintT_hpgeE->GetYaxis()->SetTitle("t_{scint} - t_{HPGe} (ns)");
    timingList->Add(ys_hpgeT_scintT_hpgeE);

  }else{
    printf("ERROR: cannot initialize histograms for unknown SMOL file format (%u).\n",smolVersion);
    exit(-1);
  }

  histsInitialized = 1; //flag so that we don't do this again

}
