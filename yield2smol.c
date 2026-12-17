#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <string.h>
#include <time.h>
#include "yield2smol.h"

// ISAC yield station MIDAS file unpacker
// this is based off of the original yield station codes
// by P. Kunz, converted to C with the ROOT interface
// stripped out

FILE *inp, *out;
int main(int argc, char *argv[])
{
   if(argc < 3){
      fprintf(stdout,"  yield2smol midas_file output_SMOL_file config_xml\n\n");
      fprintf(stdout,"    Sorts yield station MIDAS files into the\n");
      fprintf(stdout,"    SMOL event list format.\n\n");
      exit(0);
   }

   //setup the output file
   out = fopen(argv[2], "wb");
   uint64_t numSortedEvts = 0U;
   fwrite(&numSortedEvts,sizeof(uint64_t),1,out);

   //read input file
   if((inp=fopen(argv[1],"r"))==NULL){
      printf("ERROR: Cannot open the list file: %s",argv[1]);
      exit(0);
   }else{
      //sort data...
      srand(28719747); //seed random number generator (use fixed seed so that results are consistent between sorts)

      //in the original yield sort code
      uint32_t endian = 0x12345678;
      int fDoByteSwap = (int)(*(char*)(&endian) != 0x78);

      yield_midas_event *midasEvent = calloc(1,sizeof(yield_midas_event));
      if(midasEvent == NULL){
         printf("ERROR: midas event memory could not be allocated.\n");
         exit(0);
      }
      pRunInfo = calloc(1,sizeof(TRunInfo));
      if(pRunInfo == NULL){
         printf("ERROR: could not allocate run info struct.\n");
         exit(0);
      }

      uint32_t iStartTime = 0;
      uint32_t iStopTime = 0;
      
      int eventId;
      int iBankType;
      uint32_t iMADC32Channel=0;
      uint32_t iTSDivider = 1;
      double *dADCIData;
      uint32_t *iADCXData;
      double *dMCSIData;
      uint32_t *iMADC32Data;
      uint32_t *iMCSXData;
      int iBankLen;
      uint32_t iCurrentCycle = 0;
      double dRealTimeCurrent = 0;
      double dTimeStampOffset = 0;
      double dDwellTime = 0;
      double dCollectTime = 0;
      double dDecayDelay = 0;
      int iSISInputChannels = 0;
      int k = 0;

      while(readYieldMidasFile(inp, midasEvent, fDoByteSwap)){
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
         }
      }



   }
   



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