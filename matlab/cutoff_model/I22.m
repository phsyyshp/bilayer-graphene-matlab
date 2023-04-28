function I2_out = I22(omp,nf_nppp_eta_qx_eta_qy,nf_npp_etap_qx_kx_etap_qy_ky,E_npp_etap_qx_kx_etap_qy_ky,E_nppp_eta_qx_eta_qy,mu,cutoff)

I2_out = (nf_nppp_eta_qx_eta_qy- nf_npp_etap_qx_kx_etap_qy_ky)...
    ./(1i*omp-E_npp_etap_qx_kx_etap_qy_ky+E_nppp_eta_qx_eta_qy);
%  I2_out((E_nppp_eta_qx_eta_qy-mu-cutoff<=0)&(E_nppp_eta_qx_eta_qy-mu+cutoff>=0))=0;
%   I2_out((E_npp_etap_qx_kx_etap_qy_ky-mu-cutoff<=0)&(E_npp_etap_qx_kx_etap_qy_ky-mu+cutoff>=0))=0;
 I2_out((E_nppp_eta_qx_eta_qy-mu-cutoff>0)|(E_nppp_eta_qx_eta_qy-mu+cutoff<0))=0;
  I2_out((E_npp_etap_qx_kx_etap_qy_ky-mu-cutoff>0)|(E_npp_etap_qx_kx_etap_qy_ky-mu+cutoff<0))=0;