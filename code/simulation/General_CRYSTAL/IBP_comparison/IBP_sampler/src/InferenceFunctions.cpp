#include "InferenceFunctions.h"

#include <math.h>
#include <stdio.h>
#include <iostream>
#include <time.h>
#include <unistd.h>
#include <gsl/gsl_sf_exp.h>
#include <gsl/gsl_sf_log.h>
#include <gsl/gsl_blas.h>

#include <gsl/gsl_matrix.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_math.h>
#include "gsl/gsl_cdf.h"
#include "gsl/gsl_randist.h"

static void add_to_diagonal(gsl_matrix *matrix, int size, double value){
    for (int k=0; k<size; k++){
        gsl_matrix_set(matrix, k, k, gsl_matrix_get(matrix, k, k)+value);
    }
}

// Functions
int AcceleratedGibbs (int maxK,int bias, int N, int D, int K, char *C,  int *R, double alpha, double s2B, double *s2Y, gsl_matrix **Y, gsl_matrix *Z, int *nest, gsl_matrix *P, gsl_matrix *Pnon, gsl_matrix **lambda, gsl_matrix **lambdanon){
   int flagErr=0;
   int TK=2;
   gsl_matrix_view Zn;
   gsl_matrix_view Ydn;
   gsl_matrix_view Pnon_view;
   gsl_matrix_view Lnon_view;
   gsl_matrix *muy;
   gsl_matrix *s2y_p= gsl_matrix_alloc(1,1);
   gsl_matrix *aux;
   double s2y_num;
   gsl_matrix_memcpy (Pnon, P);
   for (int d =0; d<D; d++){
        gsl_matrix_memcpy (lambdanon[d], lambda[d]);
    }

   for (int n=0; n<N; n++){
       double p[TK];
       // Pnon, LambdaNon
       Zn = gsl_matrix_submatrix (Z, 0, n, K, 1);
       Pnon_view = gsl_matrix_submatrix (Pnon, 0, 0, K, K);
       // Remove observation n before forming any conditional covariance.
       matrix_multiply(&Zn.matrix,&Zn.matrix,&Pnon_view.matrix,-1,1,CblasNoTrans,CblasTrans);
       for (int d =0; d<D; d++){
               Lnon_view= gsl_matrix_submatrix (lambdanon[d], 0, 0, K, R[d]);
               Ydn= gsl_matrix_submatrix (Y[d], 0, n, R[d], 1);
               matrix_multiply(&Zn.matrix,&Ydn.matrix,&Lnon_view.matrix,-1,1,CblasNoTrans,CblasTrans);
       }
       // Pnon contains Z_-n Z_-n^T + I/s2B.  Each item has conditional
       // precision Z_-n Z_-n^T + s2Y[d] I/s2B, so its inverse is item-specific.
       gsl_matrix **SnonByDimension=(gsl_matrix **) calloc(D,sizeof(gsl_matrix*));
       for (int d=0; d<D; d++){
           SnonByDimension[d]=gsl_matrix_alloc(K,K);
           gsl_matrix_memcpy(SnonByDimension[d], &Pnon_view.matrix);
           add_to_diagonal(SnonByDimension[d], K, (s2Y[d]-1)/s2B);
           inverse(SnonByDimension[d], K);
       }
       // Sampling znk for k=1...K
       for (int k=bias; k<K; k++){
          if (gsl_matrix_get(&Zn.matrix,k,0)==1){nest[k]--;}
           if (nest[k]>0){ 
               // z_nk=0
               gsl_matrix_set (&Zn.matrix, k, 0, 0);
               double lik0=0;
               for (int d =0; d<D; d++){
                   aux = gsl_matrix_alloc(1,K);
                   matrix_multiply(&Zn.matrix,SnonByDimension[d],aux,1,0,CblasTrans,CblasNoTrans);
                   gsl_matrix_set(s2y_p,0,0,s2Y[d]);
                   matrix_multiply(aux,&Zn.matrix,s2y_p,s2Y[d],1,CblasNoTrans,CblasNoTrans);
                   s2y_num=gsl_matrix_get(s2y_p,0,0);
                   Ydn= gsl_matrix_submatrix (Y[d], 0, n, R[d], 1);
                   Lnon_view= gsl_matrix_submatrix (lambdanon[d], 0, 0, K, R[d]);
                   muy= gsl_matrix_alloc(1,R[d]);
                   matrix_multiply(aux,&Lnon_view.matrix,muy,1,0,CblasNoTrans,CblasNoTrans);   
                   if (C[d]=='c'){
                       for (int r=0; r<R[d]-1; r++){
                           lik0-=0.5/s2y_num*pow((gsl_matrix_get(&Ydn.matrix,r,0)- gsl_matrix_get(muy,0,r)),2)+0.5*gsl_sf_log(2*M_PI*s2y_num);
                           }
                       }else{
                           lik0-=0.5/s2y_num*pow((gsl_matrix_get(&Ydn.matrix,0,0)- gsl_matrix_get(muy,0,0)),2)+0.5*gsl_sf_log(2*M_PI*s2y_num);
                   }
                   gsl_matrix_free(muy);
                   gsl_matrix_free(aux);
               }

               // z_nk=1
               gsl_matrix_set (&Zn.matrix, k, 0, 1);
               double lik1=0;
               for (int d =0; d<D; d++){
                   aux = gsl_matrix_alloc(1,K);
                   matrix_multiply(&Zn.matrix,SnonByDimension[d],aux,1,0,CblasTrans,CblasNoTrans);
                   // Start the conditional variance at the residual variance.
                   gsl_matrix_set(s2y_p,0,0,s2Y[d]);
                   matrix_multiply(aux,&Zn.matrix,s2y_p,s2Y[d],1,CblasNoTrans,CblasNoTrans);
                   s2y_num=gsl_matrix_get(s2y_p,0,0);
                   Ydn= gsl_matrix_submatrix (Y[d], 0, n, R[d], 1);
                   Lnon_view= gsl_matrix_submatrix (lambdanon[d], 0, 0, K, R[d]);
                   muy= gsl_matrix_alloc(1,R[d]);
                   matrix_multiply(aux,&Lnon_view.matrix,muy,1,0,CblasNoTrans,CblasNoTrans); 
                   if (C[d]=='c'){
                       for (int r=0; r<R[d]-1; r++){
                           lik1-=0.5/s2y_num*pow((gsl_matrix_get(&Ydn.matrix,r,0)- gsl_matrix_get(muy,0,r)),2)+0.5*gsl_sf_log(2*M_PI*s2y_num);
                           }
                   }else{
                       lik1-=0.5/s2y_num*pow((gsl_matrix_get(&Ydn.matrix,0,0)- gsl_matrix_get(muy,0,0)),2)+0.5*gsl_sf_log(2*M_PI*s2y_num);
                   }
                   gsl_matrix_free(muy);
                   gsl_matrix_free(aux);
               }

               double p0= gsl_sf_log(N-nest[k])+lik0;
               double p1= gsl_sf_log(nest[k])+lik1;
               double p1_n, p0_n;
               if (p0>p1){               
                   p1_n=expFun(p1-p0);
                   p0_n=1;
               }else{ 
                   p0_n=expFun(p0-p1);
                   p1_n=1;
               }
               p1_n=p1_n/(p1_n+p0_n);
               if (isinf(p1_n) || isnan(p1_n)){
                    printf("EXECUTION STOPPED: numerical error at the sampler. \n                   Please restart the sampler and if error persists check hyperparameters. \n",n);
                    return 0;
                    }
               //sampling znk
               if (drand48()>p1_n){
                   gsl_matrix_set (&Zn.matrix, k, 0, 0);
                   p[0]=lik0;
               }else{
                   nest[k]+=1;
                   p[0]=lik1;
               }
           }else{
               gsl_matrix_set (&Zn.matrix, k, 0, 0);
           } 
       }
       for (int d=0; d<D; d++){
           gsl_matrix_free(SnonByDimension[d]);
       }
       free(SnonByDimension);

       // remove empty features
       int flagDel=0;
       int Kdel=0;
       for (int k=0; k<K;k++){
           if (nest[k]==0 && K-Kdel>1){
                Kdel++;
                flagDel=1;
                for (int kk=k; kk<K-1; kk++){
                    gsl_vector_view Zrow= gsl_matrix_row (Z,kk+1);
                    gsl_matrix_set_row (Z, kk, &Zrow.vector);
                    nest[kk]=nest[kk+1];
                }
            }

       }
       for (int k=K-Kdel; k<K; k++){
           gsl_vector_view Zrow= gsl_matrix_row (Z,k);
           gsl_vector_set_zero (&Zrow.vector);
           nest[k]=0;
           }
       K-=Kdel;
       if (flagDel){
           gsl_matrix_set_identity (P);
           matrix_multiply(Z,Z,P,1,1/s2B,CblasNoTrans,CblasTrans);
           gsl_matrix_memcpy (Pnon, P);
           Pnon_view = gsl_matrix_submatrix (Pnon, 0, 0, K, K);
           Zn = gsl_matrix_submatrix (Z, 0, n, K, 1);
           matrix_multiply(&Zn.matrix,&Zn.matrix,&Pnon_view.matrix,-1,1,CblasNoTrans,CblasTrans);
           for (int d =0; d<D; d++){
                matrix_multiply(Z,Y[d],lambda[d],1,0,CblasNoTrans,CblasTrans);
                gsl_matrix_memcpy (lambdanon[d], lambda[d]);
                Lnon_view= gsl_matrix_submatrix (lambdanon[d], 0, 0, K, R[d]);
                Ydn= gsl_matrix_submatrix (Y[d], 0, n, R[d], 1);
                matrix_multiply(&Zn.matrix,&Ydn.matrix,&Lnon_view.matrix,-1,1,CblasNoTrans,CblasTrans);
           }
       
       }
       
       // Adding new features
       if (K<maxK){
       gsl_matrix_view Znew= gsl_matrix_submatrix (Z, K, 0, TK-1, N);
       gsl_matrix_set_zero (&Znew.matrix);
       double pmax=p[0];
       double kk=0;
       for (int j=1; j<TK; j++){  
           gsl_vector_view Pnon_colum= gsl_matrix_column (Pnon, K+j-1);
           gsl_vector_set_zero (&Pnon_colum.vector);
           Pnon_colum= gsl_matrix_row (Pnon, K+j-1);
           gsl_vector_set_zero (&Pnon_colum.vector);
           gsl_matrix_set(Pnon, K+j-1, K+j-1, 1/s2B);

           Pnon_view = gsl_matrix_submatrix (Pnon, 0, 0, K+j, K+j);
           Zn = gsl_matrix_submatrix (Z, 0, n, K+j, 1);
           gsl_matrix_set (&Zn.matrix, K+j-1, 0, 1);
           double lik=0;
           for (int d =0; d<D; d++){
               gsl_matrix *Sbirth=gsl_matrix_alloc(K+j,K+j);
               gsl_matrix_memcpy(Sbirth, &Pnon_view.matrix);
               add_to_diagonal(Sbirth, K+j, (s2Y[d]-1)/s2B);
               inverse(Sbirth, K+j);
               aux = gsl_matrix_alloc(1,K+j);
               matrix_multiply(&Zn.matrix,Sbirth,aux,1,0,CblasTrans,CblasNoTrans);
               // Start the conditional variance at the residual variance.
               gsl_matrix_set(s2y_p,0,0,s2Y[d]);
               matrix_multiply(aux,&Zn.matrix,s2y_p,s2Y[d],1,CblasNoTrans,CblasNoTrans);
               s2y_num=gsl_matrix_get(s2y_p,0,0);
               Ydn= gsl_matrix_submatrix (Y[d], 0, n, R[d], 1);
               Lnon_view= gsl_matrix_submatrix (lambdanon[d], 0, 0, K+j, R[d]);
               muy= gsl_matrix_alloc(1,R[d]);
               matrix_multiply(aux,&Lnon_view.matrix,muy,1,0,CblasNoTrans,CblasNoTrans); 
               if (C[d]=='c'){
                   for (int r=0; r<R[d]-1; r++){
                       lik-=0.5/s2y_num*pow((gsl_matrix_get(&Ydn.matrix,r,0)- gsl_matrix_get(muy,0,r)),2)+0.5*gsl_sf_log(2*M_PI*s2y_num);
                       }
               }else{
                   lik-=0.5/s2y_num*pow((gsl_matrix_get(&Ydn.matrix,0,0)- gsl_matrix_get(muy,0,0)),2)+0.5*gsl_sf_log(2*M_PI*s2y_num);
               }
               gsl_matrix_free(muy);
               gsl_matrix_free(aux);
               gsl_matrix_free(Sbirth);
           }
           p[j]=lik+j*gsl_sf_log(alpha/N)-gsl_sf_log(factorial(j));

           if(pmax<p[j]){pmax=p[j];}
           kk=j;
       }
   double den=0;
   for (int k=0;k<=kk; k++){
       p[k]-=pmax;
       p[k]=expFun(p[k]);
       den+=p[k];
       
   }
   for (int k=0;k<=kk; k++){
       p[k]=p[k]/den;
   }
   int Knew=mnrnd(p, kk);
   if (Knew>0){
       for (int k=K; k<K+Knew; k++){nest[k]=1;}
       }
   K+=Knew;
   }
   //Adding Zn
   Zn = gsl_matrix_submatrix (Z, 0, n, K, 1);
   Pnon_view = gsl_matrix_submatrix (Pnon, 0, 0, K, K);
   matrix_multiply(&Zn.matrix,&Zn.matrix,&Pnon_view.matrix,1,1,CblasNoTrans,CblasTrans);
   gsl_matrix_memcpy (P, Pnon);
   for (int d =0; d<D; d++){
        Ydn= gsl_matrix_submatrix (Y[d], 0, n, R[d], 1);
        Lnon_view= gsl_matrix_submatrix (lambdanon[d], 0, 0, K, R[d]);
        matrix_multiply(&Zn.matrix,&Ydn.matrix,&Lnon_view.matrix,1,1,CblasNoTrans,CblasTrans);
        gsl_matrix_memcpy (lambda[d], lambdanon[d]);
   }

   }
   gsl_matrix_free(s2y_p);

   return K;
}



//Sample Y
void SampleY (double missing, int N, int d, int K, char Cd,  int Rd, double fd, double mud, double wd, double s2Y, double s2u, double s2theta, gsl_matrix *X, gsl_matrix *Z, gsl_matrix *Yd,  gsl_matrix *Bd, gsl_vector *thetad, const gsl_rng *seed, bool directGaussian){
    double su= sqrt(s2u);
    double sYd= sqrt(s2Y);
    double stheta= sqrt(s2theta);
    gsl_matrix_view Zn;
    gsl_matrix_view Bd_view;
    gsl_matrix *muy;
    double xnd;
    switch(Cd){
        case 'g':
            muy= gsl_matrix_alloc(1,1);
            for (int n=0; n<N; n++){
                xnd=gsl_matrix_get (X, d, n);
                Zn = gsl_matrix_submatrix (Z, 0, n, K, 1);
                Bd_view = gsl_matrix_submatrix (Bd, 0, 0, K, 1);
                matrix_multiply(&Zn.matrix,&Bd_view.matrix,muy,1,0,CblasTrans,CblasNoTrans); 
                if (xnd==missing || gsl_isnan(xnd)){
                    gsl_matrix_set (Yd, 0, n, gsl_matrix_get(muy,0,0)+  gsl_ran_gaussian (seed, sYd));
                }else if (directGaussian){
                    // Original linear-Gaussian IBP mode: the observed data are
                    // the Gaussian latent variables, with no auxiliary layer.
                    gsl_matrix_set (Yd, 0, n, xnd);
                 }else{
                    gsl_matrix_set (Yd, 0, n, (fre_1(xnd, fd, mud, wd)/s2u + gsl_matrix_get(muy,0,0)/s2Y)/(1/s2Y+1/s2u) +  gsl_ran_gaussian (seed, sqrt(1/(1/s2Y+1/s2u))));
                }
            }
            gsl_matrix_free(muy);    
            
            break;
            
        case 'p': 
            muy= gsl_matrix_alloc(1,1);
            for (int n=0; n<N; n++){
                xnd=gsl_matrix_get (X, d, n);
                Zn = gsl_matrix_submatrix (Z, 0, n, K, 1);
                Bd_view = gsl_matrix_submatrix (Bd, 0, 0, K, 1);
                matrix_multiply(&Zn.matrix,&Bd_view.matrix,muy,1,0,CblasTrans,CblasNoTrans);
                if (xnd==missing || gsl_isnan(xnd)){
                     gsl_matrix_set (Yd, 0, n, gsl_matrix_get(muy,0,0)+  gsl_ran_gaussian (seed, sYd));
                }else{
                    gsl_matrix_set (Yd, 0, n, (f_1(xnd, fd, mud, wd)/s2u + gsl_matrix_get(muy,0,0)/s2Y)/(1/s2Y+1/s2u) +  gsl_ran_gaussian (seed, sqrt(1/(1/s2Y+1/s2u))));
                }
            }
            gsl_matrix_free(muy); 
            break;
            
        case 'n': 
            muy= gsl_matrix_alloc(1,1);
            for (int n=0; n<N; n++){
                xnd=gsl_matrix_get (X, d, n);
                Zn = gsl_matrix_submatrix (Z, 0, n, K, 1);
                Bd_view = gsl_matrix_submatrix (Bd, 0, 0, K, 1);
                matrix_multiply(&Zn.matrix,&Bd_view.matrix,muy,1,0,CblasTrans,CblasNoTrans);
                if (xnd==missing || gsl_isnan(xnd)){
                     gsl_matrix_set (Yd, 0, n, gsl_matrix_get(muy,0,0)+  gsl_ran_gaussian (seed, sYd));
                }else{
                    gsl_matrix_set (Yd, 0, n, truncnormrnd(gsl_matrix_get(muy,0,0), sYd, f_1(xnd, fd, mud, wd),f_1(xnd+1, fd, mud, wd)));
                }
                if (isinf(gsl_matrix_get(Yd, 0, n)) || isnan(gsl_matrix_get(Yd, 0, n)) ){
                     printf("EXECUTION STOPPED: the distribution of attribute %d (%d in Matlab) leads to numerical errors at the sampler. \n                   Have you considered applying a pre-processing transformation to this attribute? \n",d, d+1);
                     break;
                }
            }
            gsl_matrix_free(muy); 
            break;
            
        case 'c': 
            muy= gsl_matrix_alloc(1,Rd);
            for (int n=0; n<N; n++){
                xnd=gsl_matrix_get (X, d, n);   
                Zn = gsl_matrix_submatrix (Z, 0, n, K, 1);
                Bd_view = gsl_matrix_submatrix (Bd, 0, 0, K, Rd);
                matrix_multiply(&Zn.matrix,&Bd_view.matrix,muy,1,0,CblasTrans,CblasNoTrans);
                if (xnd==missing || gsl_isnan(xnd)){
                    for(int r=0; r<Rd; r++){
                        gsl_matrix_set (Yd, r, n, gsl_matrix_get(muy,0,r)+gsl_ran_gaussian (seed, sYd));
                    }
                }else{
                    double maxY=0;
                    double ytrue=gsl_matrix_get (Yd, xnd-1, n);
                    for(int r=0; r<Rd; r++){
                        double ydr= gsl_matrix_get (Yd, r, n);
                        if ((ydr!=ytrue) & (ydr>maxY)){maxY=ydr;}
                    }
                    gsl_matrix_set (Yd, xnd-1, n, truncnormrnd(gsl_matrix_get(muy,0,xnd-1), sYd, maxY, GSL_POSINF));
                    for(int r=0; r<Rd; r++){
                        if (r!=xnd-1){
                            gsl_matrix_set (Yd, r, n, truncnormrnd(gsl_matrix_get(muy,0,r), sYd, GSL_NEGINF, gsl_matrix_get (Yd, xnd-1, n)));
                        }
                    }
                }
            }
            gsl_matrix_free(muy);
            break;
          case 'o': 
                // Sample Y
                gsl_vector *Ymax= gsl_vector_calloc (Rd); 
                gsl_vector *Ymin= gsl_vector_alloc (Rd); 
                gsl_vector_set_all (Ymin, GSL_POSINF);
                muy= gsl_matrix_alloc(1,1);
                for (int n=0; n<N; n++){
                    xnd=gsl_matrix_get (X, d, n);
                    Zn = gsl_matrix_submatrix (Z, 0, n, K, 1);
                    Bd_view = gsl_matrix_submatrix (Bd, 0, 0, K, 1);
                    
                    matrix_multiply(&Zn.matrix,&Bd_view.matrix,muy,1,0,CblasTrans,CblasNoTrans);
                    if (xnd==missing || gsl_isnan(xnd)){                        
                         gsl_matrix_set (Yd, 0, n, gsl_matrix_get(muy,0,0)+gsl_ran_gaussian (seed, sYd));
                    }else if (xnd==1){
                         gsl_matrix_set(Yd, 0, n, truncnormrnd(gsl_matrix_get(muy,0,0), sYd, GSL_NEGINF, gsl_vector_get (thetad, xnd-1)));
                         if (gsl_matrix_get(Yd, 0, n)>gsl_vector_get(Ymax,xnd-1)){gsl_vector_set(Ymax,xnd-1,gsl_matrix_get(Yd, 0, n));}
                         if (gsl_matrix_get(Yd, 0, n)<gsl_vector_get(Ymin,xnd-1)){gsl_vector_set(Ymin,xnd-1,gsl_matrix_get(Yd, 0, n));}
                    }else{
                         gsl_matrix_set(Yd, 0, n, truncnormrnd(gsl_matrix_get(muy,0,0), sYd, gsl_vector_get (thetad, xnd-2), gsl_vector_get (thetad, xnd-1)));
                         if (gsl_matrix_get(Yd, 0, n)>gsl_vector_get(Ymax,xnd-1)){gsl_vector_set(Ymax,xnd-1,gsl_matrix_get(Yd, 0, n));}
                         if (gsl_matrix_get(Yd, 0, n)<gsl_vector_get(Ymin,xnd-1)){gsl_vector_set(Ymin,xnd-1,gsl_matrix_get(Yd, 0, n));}
                    }
                    
                }
                break; 
                gsl_matrix_free(muy);
                
                //Sample Theta
                for(int r=1; r<Rd-1; r++){
                    double xlo;
                    double xhi;
                    if( gsl_vector_get (thetad, r)>gsl_vector_get(Ymax,r)){xlo=gsl_vector_get (thetad, r);}
                    else{xlo=gsl_vector_get(Ymax,r);}
                    if( gsl_vector_get (thetad, r+1)<gsl_vector_get(Ymin,r+1)){xhi=gsl_vector_get (thetad, r+1);}
                    else{xhi=gsl_vector_get(Ymin,r+1);}
                    gsl_vector_set (thetad, r, truncnormrnd(0, stheta, xlo, xhi));
                }
            
            
        
   
    }
    
}
double Samples2Y (double missing, int N, int d, int K, char Cd,  int Rd, double fd, double mud, double wd, double s2u, double s2theta, gsl_matrix *X, gsl_matrix *Z, gsl_matrix *Yd,  gsl_matrix *Bd, gsl_vector *thetad, const gsl_rng *seed, double priorShape, double priorRate){
    gsl_matrix_view Zn;
    gsl_matrix_view Bd_view;
    gsl_matrix *muy;
    double sumY=0;
    double xnd;

    muy= gsl_matrix_alloc(1,1);

    for (int n=0; n<N; n++){
        for(int r=0; r<Rd; r++){
                xnd=gsl_matrix_get (X, d, n);
                Zn = gsl_matrix_submatrix (Z, 0, n, K, 1);
                Bd_view = gsl_matrix_submatrix (Bd, 0, 0, K, 1);
                matrix_multiply(&Zn.matrix,&Bd_view.matrix,muy,1,0,CblasTrans,CblasNoTrans); 
                sumY+=pow(gsl_matrix_get (Yd, 0, n)-gsl_matrix_get(muy,0,0),2);
         }
    }
    gsl_matrix_free(muy);

    double precision= gsl_ran_gamma (seed, priorShape+N/2.0, 1/(priorRate+sumY/2));
    return 1/precision;
}


int IBPsampler_func (double missing, gsl_matrix *X, char *C, gsl_matrix *Z, gsl_matrix **B, gsl_vector **theta, int *R, double *f, double *mu,  double *w, int maxR, int bias, int N, int D, int K, double *alpha, double *s2B, double *s2Y, double s2u,int maxK,int Nsim, bool directGaussian, bool sampleAlpha, double alphaPriorShape, double alphaPriorRate, bool sampleS2B, double s2BPriorShape, double s2BPriorRate, double s2YPriorShape, double s2YPriorRate){
//Starting C function

    printf("N=%d, D=%d, K=%d\n", N, D, K);

    printf("Running inference algorithm (currently inside C++ routine...)\n");
    
       //.....INIZIALIZATION........//
    double s2theta=2;
    double stheta=sqrt(s2theta);
    // random numbers
    // The upstream sampler seeded every worker from time(NULL), which causes
    // forked HPC workers launched in the same second to share a trajectory.
    // Mix nanoseconds and the process id into the seed for independent jobs.
    struct timespec clock_value;
    clock_gettime(CLOCK_REALTIME, &clock_value);
    unsigned long seed_value = static_cast<unsigned long>(clock_value.tv_sec) ^
        static_cast<unsigned long>(clock_value.tv_nsec) ^
        (static_cast<unsigned long>(getpid()) << 16);
    srand48(seed_value);
    gsl_rng *seed = gsl_rng_alloc(gsl_rng_taus);
    gsl_rng_set(seed, seed_value);
    
    // auxiliary variables
    int Kest=K;
    gsl_matrix *P= gsl_matrix_alloc(maxK,maxK);
    gsl_matrix_set_identity (P);
    matrix_multiply(Z,Z,P,1,1/(*s2B),CblasNoTrans,CblasTrans);
    gsl_matrix *Pnon= gsl_matrix_alloc(maxK,maxK);
    
    // initialize counts
    int nest[maxK];
    for (int k=0; k<Kest; k++){
        double ncount=0;
        for (int n=0; n<N; n++){
              if(gsl_matrix_get (Z, k, n)==1){ncount++;}
        }
        nest[k]=ncount;
        }
    
    gsl_matrix **Y=(gsl_matrix **) calloc(D,sizeof(gsl_matrix*));
    gsl_matrix **lambda=(gsl_matrix **) calloc(D,sizeof(gsl_matrix*));
    gsl_matrix **lambdanon=(gsl_matrix **) calloc(D,sizeof(gsl_matrix*));
    for (int d =0; d<D; d++){
        //Initialize Y !!!!!!
         switch(C[d]){
            double xnd;
            case 'g':
                Y[d] =gsl_matrix_alloc(1,N); 
                for (int n=0; n<N; n++){
                    xnd=gsl_matrix_get (X, d, n);
                    if (xnd==missing || gsl_isnan(xnd)){
                        gsl_matrix_set (Y[d], 0, n, gsl_ran_gaussian (seed, sqrt(s2Y[d])));
                   }else{
                        gsl_matrix_set(Y[d], 0, n, fre_1(xnd, f[d], mu[d], w[d]));
                    }
                }

                break;

            case 'p': 
                Y[d] =gsl_matrix_alloc(1,N); 
                for (int n=0; n<N; n++){
                    xnd=gsl_matrix_get (X, d, n);

                    if (xnd==missing || gsl_isnan(xnd)){
                         gsl_matrix_set (Y[d], 0, n, gsl_ran_gaussian (seed, sqrt(s2Y[d])));
                    }else{
                         gsl_matrix_set(Y[d], 0, n, f_1(xnd, f[d], mu[d], w[d]) );
                    }
                }
                break;

            case 'n':
                Y[d] =gsl_matrix_alloc(1,N); 
                lambda[d] =gsl_matrix_calloc(maxK,1);
                matrix_multiply(Z,Y[d],lambda[d],1,0,CblasNoTrans,CblasTrans);
                for (int n=0; n<N; n++){
                    xnd=gsl_matrix_get (X, d, n);

                    if (xnd==missing || gsl_isnan(xnd)){
                         gsl_matrix_set (Y[d], 0, n, gsl_ran_gaussian (seed, sqrt(s2Y[d])));
                    }else{
                         gsl_matrix_set(Y[d], 0, n, f_1(xnd,f[d], mu[d], w[d]));
                    }
                }
                break;
                
            case 'c': 
                Y[d] =gsl_matrix_alloc(R[d],N);
                for (int n=0; n<N; n++){
                    xnd=gsl_matrix_get (X, d, n);                   
                    if (xnd==missing || gsl_isnan(xnd)){
                        for(int r=0; r<R[d]; r++){
                            gsl_matrix_set (Y[d], r, n, gsl_ran_gaussian(seed, sqrt(s2Y[d])));
                        }
                    }else{
                        gsl_matrix_set (Y[d], xnd-1, n, truncnormrnd(0, sqrt(s2Y[d]), 0, GSL_POSINF));
                        for(int r=0; r<R[d]; r++){
                            if (r!=xnd-1){
                                gsl_matrix_set (Y[d], r, n, truncnormrnd(0, sqrt(s2Y[d]), GSL_NEGINF, gsl_matrix_get (Y[d], xnd-1, n)));
                            }
                        }
                    }
                }
                break;
                
             case 'o': 
                Y[d] =gsl_matrix_alloc(R[d],N); 
                gsl_vector_view Xd_view = gsl_matrix_row(X, d);
                double maxX = compute_vector_max(N,missing, &Xd_view.vector);
                gsl_vector_set (theta[d], 0, -sqrt(s2Y[d]));
                for(int r=1; r<R[d]-1; r++){
                    gsl_vector_set (theta[d], r, gsl_vector_get (theta[d], r-1)+ (4*sqrt(s2Y[d])/maxX)*drand48());
                }
                gsl_vector_set (theta[d], R[d]-1, GSL_POSINF);
                for (int n=0; n<N; n++){
                    xnd=gsl_matrix_get (X, d, n);
                    
                    if (xnd==missing || gsl_isnan(xnd)){
                         gsl_matrix_set (Y[d], 0, n, gsl_ran_gaussian (seed, sqrt(s2Y[d])));
                    }else if (xnd==1){
                         gsl_matrix_set(Y[d], 0, n, truncnormrnd(0, sqrt(s2Y[d]), GSL_NEGINF, gsl_vector_get (theta[d], xnd-1)));
                    }else{
                         gsl_matrix_set(Y[d], 0, n, truncnormrnd(0, sqrt(s2Y[d]), gsl_vector_get (theta[d], xnd-2), gsl_vector_get (theta[d], xnd-1)));
                    }
                }
                 break;

        }
            lambda[d] =gsl_matrix_calloc(maxK,R[d]);
            matrix_multiply(Z,Y[d],lambda[d],1,0,CblasNoTrans,CblasTrans);
            lambdanon[d]= gsl_matrix_calloc(maxK,R[d]);        
    }
    
    printf("Before IT loop...\n");
    printf("Nsim=%d\n", Nsim);
    //....Body functions....//      
    for (int it=0; it<Nsim; it++){
        double Kaux=AcceleratedGibbs (maxK,bias,N, D, Kest, C, R, *alpha, *s2B, s2Y, Y, Z, nest, P, Pnon, lambda, lambdanon);
        if (Kaux==0){return Kest;}else{Kest= Kaux;}
        gsl_matrix_view P_view = gsl_matrix_submatrix (P, 0, 0, Kest, Kest);
        gsl_matrix *MuB = gsl_matrix_alloc(Kest,1);
        
        for (int d =0; d<D; d++){
        // With item-specific residual variance, Qinv is
        // (Z Z^T + s2Y[d] I/s2B)^-1 and the loading covariance is s2Y[d] Qinv.
        gsl_matrix *Qinv=gsl_matrix_alloc(Kest,Kest);
        gsl_matrix_memcpy(Qinv, &P_view.matrix);
        add_to_diagonal(Qinv, Kest, (s2Y[d]-1)/(*s2B));
        inverse(Qinv, Kest);
        gsl_matrix *CovB=gsl_matrix_alloc(Kest,Kest);
        gsl_matrix_memcpy(CovB, Qinv);
        gsl_matrix_scale(CovB, s2Y[d]);
        //Sample Bs
             if (C[d]=='c'){
                 gsl_vector_view Bd_view;
                 for (int r=0; r<R[d]-1; r++){
                    gsl_matrix_view L_view= gsl_matrix_submatrix (lambda[d], 0, r, Kest, 1);
                    matrix_multiply(Qinv,&L_view.matrix,MuB,1,0,CblasNoTrans,CblasNoTrans);
                    Bd_view =  gsl_matrix_subcolumn (B[d], r, 0, Kest);
                    gsl_vector_view MuB_view =  gsl_matrix_column (MuB, 0);
                    mvnrnd(&Bd_view.vector, CovB, &MuB_view.vector, Kest, seed);

                 }  
                 Bd_view =  gsl_matrix_subcolumn (B[d], R[d]-1, 0, Kest);
                 gsl_vector_set_zero (&Bd_view.vector);
             }else{
                gsl_matrix_view Lnon_view= gsl_matrix_submatrix (lambda[d], 0, 0, Kest, 1);
                matrix_multiply(Qinv,&Lnon_view.matrix,MuB,1,0,CblasNoTrans,CblasNoTrans);

                gsl_vector_view Bd_view =  gsl_matrix_subcolumn (B[d], 0, 0, Kest);
                gsl_vector_view MuB_view =  gsl_matrix_subcolumn (MuB, 0, 0, Kest);
                mvnrnd(&Bd_view.vector, CovB, &MuB_view.vector, Kest, seed);
             }


         //Sample Y  
         SampleY (missing, N, d, Kest, C[d],  R[d], f[d], mu[d], w[d], s2Y[d], s2u, s2theta, X, Z, Y[d],  B[d], theta[d], seed, directGaussian);
         if (C[d]!='c' && C[d]!='o'){
             double aux=Samples2Y (missing, N, d, Kest, C[d],  R[d], f[d], mu[d], w[d], s2u, s2theta, X, Z, Y[d],  B[d], theta[d], seed, s2YPriorShape, s2YPriorRate);
             if (aux!=0 && !isinf(aux) && !isnan(aux) ){
                s2Y[d]=aux;
             }else{ 
                return Kest; 
             }
         }

         //Update lambda
         matrix_multiply(Z,Y[d],lambda[d],1,0,CblasNoTrans,CblasTrans);     

         gsl_matrix_free(Qinv);
         gsl_matrix_free(CovB);
        }
        if (sampleS2B){
            double sumB2=0;
            int coefficientCount=0;
            for (int d=0; d<D; d++){
                int loadingColumns=(C[d]=='c') ? R[d]-1 : 1;
                for (int r=0; r<loadingColumns; r++){
                    for (int k=0; k<Kest; k++){
                        double value=gsl_matrix_get(B[d], k, r);
                        sumB2+=value*value;
                        coefficientCount++;
                    }
                }
            }
            double precision=gsl_ran_gamma(seed,
                s2BPriorShape+coefficientCount/2.0,
                1/(s2BPriorRate+sumB2/2));
            *s2B=1/precision;
            gsl_matrix_set_identity(P);
            matrix_multiply(Z,Z,P,1,1/(*s2B),CblasNoTrans,CblasTrans);
        }
        if (sampleAlpha){
            double harmonicNumber=0;
            for (int n=1; n<=N; n++){
                harmonicNumber+=1.0/n;
            }
            *alpha=gsl_ran_gamma(seed,
                alphaPriorShape+Kest,
                1/(alphaPriorRate+harmonicNumber));
        }
        gsl_matrix_free(MuB);
        }
        printf("After IT loop...\n");

    for (int d=0; d<D; d++){
        gsl_matrix_free(Y[d]);
        gsl_matrix_free(lambda[d]);
        gsl_matrix_free(lambdanon[d]);
    }
    gsl_matrix_free(P);
    gsl_matrix_free(Pnon);
    free(lambda);
    free(lambdanon);
    free(Y);
    return Kest;
}

int initialize_func (int N, int D, int maxK, double missing, gsl_matrix *X, char *C, gsl_matrix **B, gsl_vector **theta, int *R, double *f, double *mu,  double *w, double *s2Y, bool directGaussian){

    int maxR=1;
    double  maxX[D], minX[D], meanX[D],varX[D];
    gsl_vector_view Xd_view;
    for (int d=0; d<D; d++){
         Xd_view = gsl_matrix_row(X, d);
         maxX[d] = compute_vector_max(N,missing, &Xd_view.vector);
         minX[d] = compute_vector_min(N,missing, &Xd_view.vector);
         meanX[d] = compute_vector_mean(N,missing, &Xd_view.vector);
         varX[d] = compute_vector_var(N,missing, &Xd_view.vector);
         mu[d]=1;
         R[d]=1;
         w[d]=1;
          switch(C[d]){
            case 'g':   
                s2Y[d]=2;
                B[d] = gsl_matrix_calloc(maxK,1);
                if (directGaussian){
                    // Preserve the zero intercept and the original response
                    // scale required by the linear-Gaussian IBP likelihood.
                    mu[d]=0;
                    w[d]=1;
                }else{
                    mu[d]= meanX[d];
                    if (varX[d]>0){w[d]=1/sqrt(varX[d]);}
                    else{w[d]=1;}
                }
                break;
            case 'p':
                s2Y[d]=2;
                B[d] = gsl_matrix_calloc(maxK,1);
                mu[d]= minX[d]-1e-6;
                if (varX[d]>0){w[d]=1/sqrt(varX[d]);}
                else{w[d]=1;}
                break;
            case 'n':
                s2Y[d]=2;
                B[d] = gsl_matrix_calloc(maxK,1);
                mu[d]= minX[d]-1;
                if (varX[d]>0){w[d]=1/sqrt(varX[d]);}
                else{w[d]=1;}
                break;
            case 'c':
                s2Y[d]=1;
                R[d]=(int)maxX[d];
                B[d] = gsl_matrix_calloc(maxK,R[d]);
                if (R[d]>maxR){maxR=R[d];}
                break;
            case 'o':
                s2Y[d]=1;
                R[d]=(int)maxX[d];
                B[d] = gsl_matrix_calloc(maxK,1);
                theta[d] = gsl_vector_alloc(R[d]);
                if (R[d]>maxR){maxR=R[d];}
                break;
         }
    }
    return maxR;
}
