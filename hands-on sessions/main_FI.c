
#include"../include/micromegas.h"
#include"../include/micromegas_aux.h"
#include"lib/pmodel.h"

int main(int argc,char** argv)
{  int err;
   char cdmName[10];
   int spin2, charge3,cdim;

  ForceUG=1;  /* to Force Unitary Gauge assign 1 */
  //useSLHAwidth=0;
  VWdecay=0,VZdecay=0; //  Here effect of virtual decay is compensated by Higgs width. 

  if(argc==1)
  {
      printf(" Correct usage:  ./main  <file with parameters> \n");
      printf("Example: ./main data1.par\n");
      exit(1);
  }

  err=readVar(argv[1]);

  if(err==-1)     {printf("Can not open the file\n"); exit(1);}
  else if(err>0)  { printf("Wrong file contents at line %d\n",err);exit(1);}



  err=sortOddParticles(cdmName);
  if(err) { printf("Can't calculate %s\n",cdmName); return 1;}



     qNumbers(CDM[1], &spin2, &charge3, &cdim);
     printf("\nDark matter candidate is '%s' with spin=%d/2 mass=%.2E\n",CDM[1],  spin2,McdmN[1]);
     if(charge3) printf("Dark Matter has electric charge %d/3\n",charge3);
     if(cdim!=1) printf("Dark Matter is a color particle\n");
    
    
    
    
    


    double omegaFi;


    printf("\n==== Calculation of relic density =====\n");
    double TR;

      findVal("TRH", &TR);
    toFeebleList("~x1");
    
    omegaFi=darkOmegaFiDecay(TR, "h", CDM[1]);
    printf("omegaFiDecay=%.3E\n", omegaFi);

    omegaFi=darkOmegaFi(TR,CDM[1],&err);
    
    if(err) printf("darkOmegaFi error code = %d\n", err);
    else  printf("Freeze-in Omega h^2 =%.3E\n", omegaFi);
    printChannelsFi(0,0,stdout);
    


  int i;
    double Emin=1 ,sigmaV;
    double vcs_gz,vcs_gg;
    char txt[100];
    double SpA[NZ],SpE[NZ],SpP[NZ];
    double FluxA[NZ],FluxE[NZ],FluxP[NZ];
    double * SpNe=NULL,*SpNm=NULL,*SpNl=NULL;
    double Etest=Mcdm/2;
    
    
    printf("\n==== Indirect detection =======\n");
    
    sigmaV=calcSpectrum(1+4,SpA,SpE,SpP,SpNe,SpNm,SpNl ,&err);
    /* Returns sigma*v in cm^3/sec.     SpX - calculated spectra of annihilation.
     Use SpectdNdE(E, SpX) to calculate energy distribution in  1/GeV units.
     
     First parameter 1-includes W/Z polarization
     2-includes gammas for 2->2+gamma
     4-print cross sections
     */
    
    
    
    // Gathering annihilation channels ratios
    double csWW = 0.0;
    double csAWW = 0.0;
    double csZZ = 0.0;
    double csHH = 0.0;
    double csU1U1 = 0.0;
    double csU2U2 = 0.0;
    double csU3U3 = 0.0;
    double csD1D1 = 0.0;
    double csD2D2 = 0.0;
    double csD3D3 = 0.0;
    double csE1E1 = 0.0;
    double csE2E2 = 0.0;
    double csE3E3 = 0.0;
    double csNuNu = 0.0;
    double  csREST = 0.0;
    
    
    for(int i=0;vSigmaCh[i].weight>=1e-20;i++)
    {
        //printf("%g %s %s %s \n",vSigmaCh[i].weight, vSigmaCh[i].prtcl[2], vSigmaCh[i].prtcl[3], vSigmaCh[i].prtcl[4]);
        
        // DM annihilation channels
        char chnn[100]="";
        
        if (vSigmaCh[i].prtcl[2]) { strcat(chnn,vSigmaCh[i].prtcl[2]); };
        if (vSigmaCh[i].prtcl[3]) { strcat(chnn,vSigmaCh[i].prtcl[3]); };
        if (vSigmaCh[i].prtcl[4]) { strcat(chnn,vSigmaCh[i].prtcl[4]); };
        
        //printf("CHAO %g %s\n",vSigmaCh[i].weight, chnn);
        
        if(strcmp(chnn,"W+W-") == 0) {csWW   += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"ZZ") == 0)   {csZZ   += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"HH") == 0)   {csHH   += sigmaV*vSigmaCh[i].weight;}
        
        // Up quark channel
        if(strcmp(chnn,"u1U1") == 0) {csU1U1 += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"u2U2") == 0) {csU2U2 += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"u3U3") == 0) {csU3U3 += sigmaV*vSigmaCh[i].weight;}
        
        // Down quark channel
        if(strcmp(chnn,"d1D1") == 0) {csD1D1 += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"d2D2") == 0) {csD2D2 += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"d3D3") == 0) {csD3D3 += sigmaV*vSigmaCh[i].weight;}
        
        // Charged leptons channel
        if(strcmp(chnn,"e1E1") == 0) {csE1E1 += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"e2E2") == 0) {csE2E2 += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"ta-ta+") == 0) {csE3E3 += sigmaV*vSigmaCh[i].weight;}
        
        // Neutrino channels
        if(strcmp(chnn,"veve~") == 0) {csNuNu += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"vmvm~") == 0) {csNuNu += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"vtvt~") == 0) {csNuNu += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"vevm~") == 0) {csNuNu += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"vevt~") == 0) {csNuNu += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"vmvt~") == 0) {csNuNu += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"vmve~") == 0) {csNuNu += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"vtve~") == 0) {csNuNu += sigmaV*vSigmaCh[i].weight;}
        if(strcmp(chnn,"vtvm~") == 0) {csNuNu += sigmaV*vSigmaCh[i].weight;}
        
        
        // DM annihilaties into 3 particles: A W+ W-
        if(strcmp(chnn,"AW+W-") == 0) {csAWW += sigmaV*vSigmaCh[i].weight;}
        
        // Sum of the unlisted channels
        csREST = sigmaV - (csWW + csAWW + csZZ + csHH + csU1U1 + csU2U2 + csU3U3 + csD1D1 + csD2D2 + csD3D3 + csE1E1 + csE2E2 + csE3E3 + csNuNu);
        
    }


 double pA0[2],pA5[2],nA0[2],nA5[2];
  double Nmass=0.939; /*nucleon mass*/
  double SCcoeff;
  double csSIp,csSIn,csSDp,csSDn;
  int sI,sD;
printf("\n==== Calculation of CDM-nucleons amplitudes  =====\n");

  nucleonAmplitudes(CDM[1], pA0,pA5,nA0,nA5);
  printf("%s-nucleon micrOMEGAs amplitudes \n",CDM[1]);
  printf("proton:  SI  %.3E  SD  %.3E\n",pA0[0],pA5[0]);
  printf("neutron: SI  %.3E  SD  %.3E\n",nA0[0],nA5[0]); 
            
  SCcoeff=4/M_PI*3.8937966E8*pow(Nmass*Mcdm/(Nmass+ Mcdm),2.);
  csSIp=  SCcoeff*pA0[0]*pA0[0];  
  csSDp=3*SCcoeff*pA5[0]*pA5[0];  
  csSIn=  SCcoeff*nA0[0]*nA0[0];  
  csSDn=3*SCcoeff*nA5[0]*nA5[0];  
                  
  printf("\n%s-nucleon cross sections[pb] ====\n",CDM[1]);
  printf(" proton  SI %.3E  SD %.3E\n",csSIp,csSDp);
  printf(" neutron SI %.3E  SD %.3E\n",csSIn,csSDn);


    printf("RESULTS:relic=%.4f,csp=%.3E,csww=%.3E\n",omegaFi,csSIp,csWW);

  return 0;
}
