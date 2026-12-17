#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <string.h>
#include <time.h>
#include "smol-format.h"
#include "yield-midas-format.h"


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

      readYieldMidasFile(inp, midasEvent, fDoByteSwap);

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