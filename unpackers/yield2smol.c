#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <string.h>
#include <time.h>
#include "yield2smol.h"

// ISAC yield station MIDAS file unpacker
// this is based off of the original yield station codes
// by P. Kunz, converted to C by J. Williams, with the 
// ROOT interface stripped out

// buildAll flag should be used at the end of the run
// otherwise, we only events starting in the first half
// of the buffer, in an attempt to avoid cutting off
// hits that aren't in the buffer yet
void buildEvtsFromHitBuf(FILE *out, const uint8_t buildAll){
   
   uint16_t numEvtsToBuild = 0;
   memset(hitBuildFlag,0,sizeof(hitBuildFlag));
   memset(numHitsInEvt,0,sizeof(numHitsInEvt));

   //search buffer for coincident hits and flag them
   for(int i=0; i<numHitsinBuf; i++){
      if((buildAll == 0)&&(i>=(numHitsinBuf/2))){
         break;
      }
      if(hitBuildFlag[i] == 0){
         //build this hit and coincident hits into an event
         numEvtsToBuild++;
         if(numEvtsToBuild > MAX_EVTS_IN_BUF){
            break;
         }
         hitBuildFlag[i]=numEvtsToBuild;
         numHitsInEvt[numEvtsToBuild-1]++;
         for(int j=i+1; j<numHitsinBuf; j++){
            if(hitBuildFlag[j] == 0){
               if(fabs(hitBuf[j].timeUs - hitBuf[i].timeUs) < EVT_BUILD_WINDOW){
                  hitBuildFlag[j]=numEvtsToBuild;
                  numHitsInEvt[numEvtsToBuild-1]++;
               }
            }
         }
      }
   }

   //build flagged hits into events and write them to the output file
   uint8_t numHitsBuiltInEvt;
   for(int i=0; i<numEvtsToBuild; i++){
      numHitsBuiltInEvt = 0;
      if(numHitsInEvt[i] > 1){
         //write out the hit counter
         uint8_t hitCtr = (uint8_t)(numHitsInEvt[i] & 63U);
         hitCtr |= (uint8_t)(1U << 6); //validation bit
         fwrite(&hitCtr,sizeof(uint8_t),1,out);
      }
      for(int j=0; j<numHitsinBuf; j++){
         if(hitBuildFlag[j] == i+1){
            numHitsBuiltInEvt++;
            //write out hit data
            fwrite(&hitBuf[j],sizeof(yield_hit),1,out);
            /*if(numHitsInEvt[i] > 1){
               printf(" coinc hit %u, ch: %u, en: %f, t: %f\n",numHitsBuiltInEvt,hitBuf[j].chan & 63U,hitBuf[j].energy,hitBuf[j].timeUs);
            }*/
         }
      }
      if(numHitsBuiltInEvt != numHitsInEvt[i]){
         printf("ERROR: mismatch in number of hits built into event (%u) vs. expected (%u).\n",numHitsBuiltInEvt,numHitsInEvt[i]);
         exit(0);
      }
      numSortedEvts++;
   }

   //clear built hits from the buffer
   for(int i=0; i<numHitsinBuf; i++){
      if(hitBuildFlag[i] != 0){
         for(int j=i; j<(numHitsinBuf-1); j++){
            hitBuildFlag[j] = hitBuildFlag[j+1];
            memcpy(&hitBuf[j],&hitBuf[j+1],sizeof(yield_hit));
         }
         memset(&hitBuf[numHitsinBuf-1],0,sizeof(yield_hit));
         hitBuildFlag[numHitsinBuf-1]=0;
         numHitsinBuf--;
      }
   }
}

void addHitToBuf(FILE *out, yield_hit *hit){
   if(numHitsinBuf >= HIT_BUFSIZE){
      buildEvtsFromHitBuf(out,0);
   }
   if(numHitsinBuf >= HIT_BUFSIZE){
      printf("ERROR: buffer overflow even after building events.\n");
      exit(0);
   }else{
      memcpy(&hitBuf[numHitsinBuf],hit,sizeof(yield_hit));
      numHitsinBuf++;
   }
}

char line[256];
void parseXMLCalFile(char *filename){

   int calCh = 0;
   int calInd = 0;

   FILE *inp;
   if((inp=fopen(filename,"r"))==NULL){
      printf("ERROR: Cannot open the calibration file: %s\n",filename);
      exit(0);
   }
   char *tok;
   while(!(feof(inp))){ //go until the end of file is reached

		if(fgets(line,256,inp)!=NULL){ //get an entire line

			//printf("line: %s\n",line);
         tok=strtok(line,"<");
         if(tok!=NULL){
            tok=strtok(NULL,"\"");
            if(tok!=NULL){
               if(strcmp(tok,"Double_t v=")==0){
                  tok=strtok(NULL,"\"");
                  if(tok!=NULL){
                     //printf("tok: %s\n",tok);
                     yieldCalPar[calCh][calInd] = atof(tok);
                     calInd++;
                     if(calInd > 2){
                        calInd = 0;
                        calCh++;
                        if(calCh >= MAX_YIELD_CH){
                           break;
                        }
                     }
                  }
               }
            }
         }
      }
   }
   fclose(inp);
   printf("Read calibration from: %s\n",filename);
   for(int i=0; i<MAX_YIELD_CH; i++){
      printf("Channel %i: [%f %f %e]\n",i,yieldCalPar[i][0],yieldCalPar[i][1],yieldCalPar[i][2]);
   }
}

float getECal(int val, const uint32_t ch){
   if(ch >= MAX_YIELD_CH){
      //invalid channel
      return 0.0f;
   }
   double dVal = (double)val;
   dVal += ((double)(rand()) / (double)(RAND_MAX)); //smooth ADC values
   return (float)(yieldCalPar[ch][0] + yieldCalPar[ch][1]*dVal + yieldCalPar[ch][2]*dVal*dVal);
}

FILE *inp, *out;
int main(int argc, char *argv[]){

   if(argc < 3){
      fprintf(stdout,"  yield2smol midas_file output_SMOL_file calibration_xml\n\n");
      fprintf(stdout,"    Sorts yield station MIDAS files into the\n");
      fprintf(stdout,"    SMOL event list format.\n\n");
      fprintf(stdout,"    midas_file corresponds to an uncompressed\n");
      fprintf(stdout,"    (non-gzipped) .mid file.\n\n");
      fprintf(stdout,"    Calibration files follow the yield station\n");
      fprintf(stdout,"    convention, in XML format with each calibration\n");
      fprintf(stdout,"    coefficient on a separate line in the format:\n\n");
      fprintf(stdout,"       <Double_t v=\"1.48378\"/>\n\n");
      fprintf(stdout,"    with 3 coefficients per channel (const, lin, quad),\n");
      fprintf(stdout,"    specified in the same channel order as the ADC.\n");
      
      exit(0);
   }

   //setup the output file
   out = fopen(argv[2], "wb");
   numSortedEvts = 0U;
   fwrite(&numSortedEvts,sizeof(uint64_t),1,out);

   //read input file
   if((inp=fopen(argv[1],"r"))==NULL){
      printf("ERROR: Cannot open the list file: %s",argv[1]);
      exit(0);
   }else{
      //sort data...
      srand(28719747); //seed random number generator (use fixed seed so that results are consistent between sorts)

      //setup default calibration
      for(uint8_t i=0; i<MAX_YIELD_CH; i++){
         yieldCalPar[i][0] = 0.0;
         yieldCalPar[i][1] = 1.0;
         yieldCalPar[i][2] = 0.0;
      }

      //read calibration
      if(argv[3] != NULL){
         parseXMLCalFile(argv[3]);
      }else{
         printf("No calibration file provided, assuming default calibration parameters [0 1 0] for all channels.\n");
         printf("\n");
      }

      //in the original yield sort code
      uint32_t endian = 0x12345678;
      int fDoByteSwap = (int)(*(char*)(&endian) != 0x78);

      yield_midas_event *midasEvent = (yield_midas_event*)calloc(1,sizeof(yield_midas_event));
      if(midasEvent == NULL){
         printf("ERROR: MIDAS event memory could not be allocated.\n");
         exit(0);
      }
      pRunInfo = (TRunInfo*)calloc(1,sizeof(TRunInfo));
      if(pRunInfo == NULL){
         printf("ERROR: could not allocate run info struct.\n");
         exit(0);
      }

      yield_hit *yieldHit = (yield_hit*)calloc(1,sizeof(yield_hit));
      if(yieldHit == NULL){
         printf("ERROR: could not allocate output hit data struct.\n");
         exit(0);
      }

      //setup hit buffer
      memset(hitBuf,0,sizeof(hitBuf));
      numHitsinBuf = 0;

      uint32_t iStartTime = 0;
      uint32_t iStopTime = 0;
      
      int eventId;
      int iBankType;
      uint32_t iMADC32Channel=0;
      uint32_t iCycleCount = 0;
      uint32_t iTSDivider = 1;
      uint32_t iCycleCountPrev = 0;
      double *dADCIData;
      uint32_t *iADCXData;
      double *dMCSIData;
      uint32_t *iMADC32Data;
      uint32_t *iMCSXData;
      int iBankLen;
      uint32_t w, val, chan, range;
      uint32_t iOverflowCount = 0;
      uint32_t iUnderflowCount = 0;
      uint32_t iCurrentCycle = 0;
      uint32_t iEventCount = 0;
      uint32_t iGateEventCount = 0;
      uint32_t iGateEventCountTotal = 0;
      uint32_t iGateEventCountPrev = 0;
      double dRealTimeCurrent = 0;
      double dTimeStampCurrent = 0;
      double dTimeStampOffset = 0;
      double dDwellTime = 0;
      double dCollectTime = 0;
      double dDecayDelay = 0;
      double dMADC32TimeStamp = 0;
      double dMADC32Time =0;
      double dMADC32Gate1Time=0;
      double dMADC32BusyTime=0;
      double dMADC32DeadTime=0;
      double dMADC32ConversionTime=0;
      double dMADC32DeadTimeTotal=0;
      uint32_t iMADC32TimeStampCounter, iMADC32EventCounter;
      double dMADC32BusyTimePrev=0;
      uint32_t iMADC32TimeStampCounterPrev=0;
      uint32_t iMADC32EventCounterPrev=0;
      int iSISInputChannels = 0;
      int k = 0;
      uint8_t bGetEvent = 0;
      uint8_t goodEvtFound = 0;

      while(readYieldMidasFile(inp, midasEvent, fDoByteSwap)){
         goodEvtFound = 0;
         eventId = midasEvent->fEventHeader.fEventId;
         if ((eventId & 0xFFFF) == 0x8000){
            // begin run
            //event->Print();
            iStartTime = midasEvent->fEventHeader.fTimeStamp;
            
            if(iStartTime > 1523565771){
               iLegacyLevel = 1;
               iAdcChannelID = ADC_V1785_MAX_CHANNLES;
            }else{
               iLegacyLevel = 0;
               iAdcChannelID = 0;
            }

         }else if (eventId == EVID_RUNINFO){
            if(!iStartTime){
               iStartTime = midasEvent->fEventHeader.fTimeStamp;
               
               if(iStartTime > 1523565771){
                  iLegacyLevel = 1;
                  iAdcChannelID = ADC_V1785_MAX_CHANNLES;
               }else{
                  iLegacyLevel = 0;
                  iAdcChannelID = 0;
               }
            }

            int *pByte;
            yieldMidasFindBank("RUNI", &iBankLen, &iBankType, (void **) &pByte, midasEvent);
            printf("pRunInfo->MCSChannels: %i\n",((TRunInfo *) pByte)->MCSChannels);
            dDwellTime = ((TRunInfo *) pByte)->DwellTime;
            printf("pRunInfo->DwellTime: %f\n",dDwellTime);
            printf("pRunInfo->Cycles: %i\n",((TRunInfo *) pByte)->Cycles);
            printf("pRunInfo->WaitBeforeNextCycle: %f\n",((TRunInfo *) pByte)->WaitBeforeNextCycle);
            printf("pRunInfo->TapeEnabled: %i\n",((TRunInfo *) pByte)->TapeEnabled);
            dCollectTime = ((TRunInfo *) pByte)->CollectTime;
            printf("pRunInfo->CollectTime: %f\n", dCollectTime);
            dRealTimeCurrent = ((TRunInfo *) pByte)->DecayTime;
            printf("pRunInfo->DecayTime: %f\n",dRealTimeCurrent);
            printf("pRunInfo->CollectDelay: %f\n",((TRunInfo *) pByte)->CollectDelay);
            dDecayDelay = ((TRunInfo *) pByte)->DecayDelay;
            printf("pRunInfo->DecayDelay: %f\n",dDecayDelay);
            //strncpy(cTargetID, ((TRunInfo *) pByte)->TargetID,255);
            //cout << "pRunInfo->TargetID " << cTargetID << endl;
            iSISInputChannels = ((TRunInfo *) pByte)->SISInputChannels;
            
            /*cout << "pRunInfo->RunComment " << ((TRunInfo *) pByte)->RunComment << endl;
            cout << "pRunInfo->ProtonBeamCurrent " << ((TRunInfo *) pByte)->ProtonBeamCurrent << endl;
            cout << "pRunInfo->IonSource " << ((TRunInfo *) pByte)->IonSource << endl;
            cout << "pRunInfo->TargetMaterial " << ((TRunInfo *) pByte)->TargetMaterial << endl;
            cout << "pRunInfo->Scintillator " << ((TRunInfo *) pByte)->Scintillator << endl;
            cout << "pRunInfo->TargetThickness " << ((TRunInfo *) pByte)->TargetThickness << endl;
            cout << "pRunInfo->LaserActive " << ((TRunInfo *) pByte)->LaserActive << endl;*/
            
            if((iSISInputChannels<1) || (iSISInputChannels>31)) iSISInputChannels = 4; // if not reasonable set to standard 4 channels
            if(iLegacyLevel==1){
                iTSDivider = ((TRunInfo *) pByte)->MAdc32TSDivider;
                if (iTSDivider==0) iTSDivider = 0x10000;
                printf("pRunInfo->MAdc32TSDivider: %i\n",iTSDivider);
            }
	         memcpy(pRunInfo, pByte, sizeof(TRunInfo));
            
         }else if ((eventId & 0xFFFF) == 0x8001){

            // end run
            //event->Print();
            iStopTime = midasEvent->fEventHeader.fTimeStamp;
            printf("Run measurement time: %i\n",((int)iStopTime - (int)iStartTime));

         }else if ((eventId == EVID_MCS)){

            //if (k>0) HandleDecayMidasEvent(event);
            yieldMidasFindBank("MCSI", &iBankLen, &iBankType, (void **) &dMCSIData, midasEvent);
            if(yieldMidasFindBank("MCSX", &iBankLen, &iBankType, (void **) &iMCSXData, midasEvent)){

               for(int n=0; n < iBankLen; n+=iSISInputChannels){
                  if((iCurrentCycle != ((uint32_t) dMCSIData[1])) && (((uint32_t) dMCSIData[1]) > 0)){
                     k++;
                     if (iMCSXData[1] == 1)
                     {
                        iCurrentCycle = (int) dMCSIData[1];
                        printf("Cycle: %u retrieved\n", iCurrentCycle);
                        dTimeStampOffset = dDwellTime * (k-1);
                        k=0;

                     }
                  }
                  iMCSXData = &iMCSXData[iSISInputChannels];
               }
            }
         }else if ((eventId == EVID_MADC32) && (iAdcChannelID >= ADC_V1785_MAX_CHANNLES)){
            bGetEvent = 1;
            
            if(iLegacyLevel == 0){
               yieldMidasFindBank("MADI", &iBankLen, &iBankType, (void **) &dADCIData, midasEvent);
               if(((uint32_t) dADCIData[1]) > 0){
                  iCycleCount = (uint32_t) dADCIData[1];
               }
            }else if (iLegacyLevel == 1){
               yieldMidasFindBank("MADI", &iBankLen, &iBankType, (void **) &iMADC32Data, midasEvent);
               if(((uint32_t) iMADC32Data[0]) > 0){
                  iCycleCount = iMADC32Data[0];
               }
               if(iCycleCount > iCycleCountPrev){
                  iMADC32EventCounterPrev = 0;
                  dMADC32BusyTimePrev = 0.0;
                  iMADC32TimeStampCounterPrev = 0;
               }
               iMADC32EventCounter = (((iMADC32Data[2]<<16)&0xffff0000) + (iMADC32Data[1]&0x0000ffff));
               iMADC32TimeStampCounter = (((iMADC32Data[4]<<16)&0xffff0000) + (iMADC32Data[3]&0x0000ffff));
               dMADC32BusyTime = 1.e-6 * (((iMADC32Data[6]<<16)&0xffff0000) + (iMADC32Data[5]&0x0000ffff));
               dMADC32Gate1Time = 1.e-6 * (((iMADC32Data[8]<<16)&0xffff0000) + (iMADC32Data[7]&0x0000ffff));
               dMADC32Time = 1.e-6 * (((iMADC32Data[10]<<16)&0xffff0000) + (iMADC32Data[8]&0x0000ffff) + (iMADC32Data[11]&0x0000ffff)* 0x100000000);
               dMADC32DeadTime = 1/(1-(dMADC32BusyTime-dMADC32BusyTimePrev) / ((iMADC32TimeStampCounter-iMADC32TimeStampCounterPrev)*6.25e-8*iTSDivider));
               dMADC32ConversionTime = (dMADC32BusyTime-dMADC32BusyTimePrev)/(iMADC32EventCounter-iMADC32EventCounterPrev);
               /*cout << "Cycle = " << iCycleCount;
               cout << "   iMADC32EventCounter = " << iMADC32EventCounter-iMADC32EventCounterPrev;
               cout << "   dMADC32TimeStampCounter [s] = " << (iMADC32TimeStampCounter-iMADC32TimeStampCounterPrev)*6.25e-8*iTSDivider;
               cout << "   dMADC32BusyTime [s] = " << dMADC32BusyTime-dMADC32BusyTimePrev;
               cout << "   dMADC32Gate1Time [s] = " << dMADC32Gate1Time;
               cout << "   dMADC32Time [s] = " << dMADC32Time;
               cout << "   dMADC32ConversionTime [s] = " << dMADC32ConversionTime;
               cout << "   dMADC32DeadTime [1/s] = " << dMADC32DeadTime << endl;*/
               dMADC32DeadTimeTotal = dMADC32DeadTimeTotal + dMADC32BusyTime-dMADC32BusyTimePrev;
               
               iCycleCountPrev = iCycleCount;
               iMADC32EventCounterPrev = iMADC32EventCounter;
               dMADC32BusyTimePrev = dMADC32BusyTime;
               iMADC32TimeStampCounterPrev = iMADC32TimeStampCounter; 
               
            }

            uint16_t data_sig, subheader,module_id, output_format,adc_resolution, datawordcount;
            uint16_t event_sig;
            uint32_t time_stamp, i;

            yieldMidasFindBank("MADX", &iBankLen, &iBankType, (void **) &iADCXData, midasEvent);

            int n=0;
            
            while( n < iBankLen){

               w = *iADCXData;

               data_sig = ((w>>30)&0x3);
               
               if(data_sig == 0x1) {
                  //case 0x1: // Header - Begin of Event
                  subheader = ((w>>24)&0x3f);
                  module_id = ((w>>16)&0xff);
                  output_format = ((w>>15)&0x1);
                  adc_resolution = ((w>>12)&0x3);
                  datawordcount = ((w)&0xfff);
                  i = datawordcount;
                  iADCXData++;
                  n++;
                  /*
                  printf("Data[%2.2i]:0x%08x  : data_sig %2x : subheader %2x : module_id %2x : output_format %1x : adc_resolution %1x : datawordcount %3x : Banklen %d : count %d\n", i, w, data_sig, subheader, module_id, output_format, adc_resolution, datawordcount, iBankLen, n);
                  */
                  iGateEventCountTotal++;
                  val = 0;
                  while((datawordcount > 1) && (i>0)){
                     w = *iADCXData;
                     data_sig = ((w>>30)&0x3);
                     
                     switch(data_sig){
                        case 0x0: // Data
                           event_sig = ((w>>21)&0x3f);
                           chan = ((w>>16)&0x1f);
                           output_format = ((w>>15)&0x1);
                           range = ((w>>14)&0x1);
                           
                           if((chan == iMADC32Channel) && bGetEvent){
                              // iGateEventCountTotal++;
                              if(!range){
                                 val = ((w)&0x1fff);
                              }
                           }
                           //printf("Data[%2.2i]:0x%08x  : event_sig %2x : channel_number %2x : output_format %2x : out_of_range %1x : adc_amp %3x\n", i, w, event_sig, chan, output_format, range, val);

                           break;
                        case 0x3: // End of Event
                           if(iLegacyLevel<1){
                              dMADC32TimeStamp = 0; //JW: is this correct, or is there a way to get this time still?
                           }else{
                              time_stamp = ((w)&0x3fffffff);
                              dMADC32TimeStamp = ((double) time_stamp)*6.25e-8*iTSDivider; //JW: we don't do anything with the dead time dMADC32DeadTime
                              //printf("Data[%2.2i]:0x%08x  : time_stamp %i = %f s \n", i, w, time_stamp, dMADC32TimeStamp);
                              if(val) {
                                 //fill spectrum (here is where we will fill the SMOL tree eventually)
                                 //aSpectrumCurrent[val] = aSpectrumCurrent[val]+dMADC32DeadTime;   // add MADC32 event with dead time correction
                                 //aSpectrumCurrent[val] = aSpectrumCurrent[val]+1.0;   // add MADC32 event
                                 
                                 /*if (f2dhist){
                                    f2dhist->Fill(Bin2Energy(val),dMADC32TimeStamp,dMADC32DeadTime);
                                 }*/

                                 
                              }
                           }
                           yieldHit->energy = getECal(val,8);
                           yieldHit->chan = (uint8_t)(chan & 63U);
                           yieldHit->timeUs = (float)(dMADC32TimeStamp*1.0E6);
                           //printf("iMADC32Channel: %i\n",iMADC32Channel);
                           //printf("EVID_MADC32 - ll: %i, ch: %u, en: %f, t: %f\n",iLegacyLevel,yieldHit->chan,yieldHit->energy,yieldHit->timeUs);
                           //write data to SMOL file
                           yieldHit->chan |= (uint8_t)(1U << 7); //set data validation bit
                           addHitToBuf(out,yieldHit); //will automatically build events from hits once the buffer fills up
                           iEventCount++;
                           val = 0;
                           break;
                        
                        default:
                        break;
                     }
                     i--;
                     iADCXData++;
                     n++;
                  }
               }else{
                  iADCXData++;
                  n++;
               }
 
            }
                //cout << "GateEventCountTotal: " << iGateEventCountTotal<<  endl;

         }else if ((eventId == EVID_ADC) && (iLegacyLevel==0)){
            bGetEvent = 1;
            
            yieldMidasFindBank("ADCI", &iBankLen, &iBankType, (void **) &dADCIData, midasEvent);
            if(((uint32_t) dADCIData[1]) > 0){
               /*if(((uint32_t) dADCIData[2])+0xFFFFF < iGateEventCount) {
                  iGateEventCountTotal = iGateEventCountTotal + 0xFFFFFF;
                  cout << "event # " << iGateEventCountTotal << "\t" << ((uint32_t) dADCIData[2]) << "\t" << iGateEventCount << endl;
               }
               iGateEventCount = ((uint32_t) dADCIData[2]);*/
               dTimeStampCurrent = dADCIData[0]- dTimeStampOffset-dDecayDelay-dCollectTime;
               iCycleCount = (uint32_t) dADCIData[1];

               yieldMidasFindBank("ADCX", &iBankLen, &iBankType, (void **) &iADCXData, midasEvent);
               //cout << "event # " << k << "\t" << dADCIData[2] << "\t" << dADCIData[1] << endl;
               //iCurrentCycle = (int) dADCIData[1];
               // cout << "Number of Bins: " << iCurrentCycle << endl;
               for(int n=0; n < iBankLen; n++){
                  if(!n){
                     iGateEventCountPrev = iGateEventCount;
                  }
                  w = *iADCXData;
                  if (!((w>>24)&0x7)) { // check data word format: bit 24-26 = 000
                  
                     chan = (w>>18)&0x7;
                     range = ((w>>17)&0x1);
                     //cout << "ADC Channel: " << chan << " range: " << range << endl;
                     val  = (w&0x1FFF);
                     //cout << val << "\t";
                     if((w&0x1000)){
                        iOverflowCount++;
                        printf("%u Overflow: %u\n",iOverflowCount,val);
                     }
                     if((w&0x2000)){
                        iUnderflowCount++;
                        printf("%u Underflow: %u\n",iUnderflowCount,val);
                     }
                     /*if((iCycleCount == iCurrentCycle) && (chan == fNumberEntryAdcChannel->GetIntNumber()) && bGetEvent)*/
                     //if((chan == ((uint32_t)fNumberEntryAdcChannel->GetIntNumber())) && bGetEvent){ //JW: channel check here is for the ROOT interface
                     if(bGetEvent){
                        
                        if(!range) {
                           //aSpectrumCurrent[val] = aSpectrumCurrent[val] + 1.0;   // add only V1785 high range events (1mV/bin)
                           yieldHit->energy = getECal(val,chan);
                           yieldHit->chan = (uint8_t)(chan & 63U);
                           yieldHit->timeUs = (float)(dTimeStampCurrent*1.0E6);
                           //printf("EVID_ADC - ch: %u, en: %f, t: %f\n",yieldHit->chan,yieldHit->energy,yieldHit->timeUs);
                           //write data to SMOL file
                           yieldHit->chan |= (uint8_t)(1U << 7); //set data validation bit
                           addHitToBuf(out,yieldHit); //will automatically build events from hits once the buffer fills up
                           iEventCount++;
                        }
                     }
                  }
                  if (((w>>24)&0x4)) { // check EOB word format: bit 24-26 = 100
                  
                     iGateEventCount = (w&0xFFFFFF);
                     if(iCycleCount > iCycleCountPrev){
                        printf("iGateEventCount: %u, iGateEventCountPrev: %u, iGateEventCountTotal: %u\n",iGateEventCount,iGateEventCountPrev,iGateEventCountTotal);
                        iGateEventCountPrev = iGateEventCount;
                        iCycleCountPrev = iCycleCount;
                     }else if(iGateEventCount < iGateEventCountPrev){
                        printf("ADC GATE OVERFLOW - iGateEventCount: %u, iGateEventCountPrev: %u\n",iGateEventCount,iGateEventCountPrev);
                     }

                  }
                  if (((w>>24)&0x6)==0x6) { // check invalid data: bit 24-26 = 110
                     printf(" invalid data: %u\n",iEventCount);
                  }
                  iADCXData++;
               }
               if(bGetEvent){
                  iGateEventCountTotal = iGateEventCountTotal + iGateEventCount - iGateEventCountPrev;
               }
               //cout << "GateEventCountTotal: " << iGateEventCountTotal<< "  GateEventCount: " << iGateEventCount<< "  GateEventCountPrev: " << iGateEventCountPrev << endl;
               //if(iEventCount != 0xFFFFFF) iEventCountTotal = iEventCount;
            }
         }
         
      }

      free(midasEvent);
      free(pRunInfo);
      free(yieldHit);

      printf("Finished reading file: %s\n",argv[1]);

   }

   //build any remaining events in the hit buffer
   buildEvtsFromHitBuf(out,1);

   //finish writing SMOL file
   //number of sorted events in SMOL format can only be 48 bits
   if(numSortedEvts > 0xFFFFFFFFFFFF){
      printf("WARNING: number of output events (%10ld) truncated to %10ld.\n",numSortedEvts,(uint64_t)(numSortedEvts & 0xFFFFFFFFFFFF));
   }
   numSortedEvts &= 0xFFFFFFFFFFFF;
   uint64_t smolFormatVersion = YIELD_STATION;
   numSortedEvts |= (smolFormatVersion << 48);
   //rebuild header
   fseek(out,0,SEEK_SET);
   fwrite(&numSortedEvts,sizeof(uint64_t),1,out);
   fclose(out);
   fclose(inp);
   printf("Wrote %10lu separated events to output file: %s\n",numSortedEvts & 0xFFFFFFFFFFFF,argv[2]);
   
   exit(0);
}