# Fijado tras inspeccionar esquemas y tamaños, antes de calcular correlaciones nuevas.
PANEL={
 'sintesis_GABA':'GAD1 GAD2 SLC32A1 SLC6A1',
 'vesiculas':'SYP SYN1 SYN2 VAMP2 SNAP25 STX1A STX1B STXBP1 CPLX1 CPLX2 SYT1 RAB3A UNC13A RIMS1 DNM1',
 'plasticidad':'NRN1 WWC1 ARC BDNF NTRK2 GAP43 CAMK2A CAMK2B CREB1 DLG4 HOMER1 GRIA1 GRIA2',
 'actividad':'FOS FOSB JUN JUNB EGR1 EGR2 NPAS4 ARC NR4A1 IER2 DUSP1',
 'energia':'NDUFS1 NDUFS2 NDUFS3 NDUFS7 NDUFS8 SDHA SDHB UQCRC1 UQCRC2 COX4I1 COX5A COX5B ATP5F1A ATP5F1B ATP5F1C CS IDH3A MDH2',
 'NAD_axon':'NAMPT NMNAT1 NMNAT2 NMNAT3 NADSYN1 NMRK1 NADK SLC25A51',
 'estres':'HSPA1A HSPA1B HSPB1 HSP90AA1 HSPH1 DNAJB1 ATF3 ATF4 DDIT3 XBP1 HSPA5',
 'receptor_GABA':'GABRA1 GABRA2 GABRA3 GABRA4 GABRA5 GABRB1 GABRB2 GABRB3 GABRG2 GABBR1 GABBR2 GPHN ARHGEF9',
 'receptor_SST':'SSTR1 SSTR2 SSTR3 SSTR4 SSTR5',
 'cloruro':'SLC12A5',
 'captacion_glu':'SLC1A2 SLC1A3 GLUL',
 'soporte_glial':'APOE ABCA1 CLU LRP1 SLC16A1 SLC16A3 GJA1 KCNJ10 AQP4',
 'complemento':'C1QA C1QB C1QC C3 C3AR1 ITGAM ITGB2 TYROBP',
 'controles':'TBP PPIA RPLP0 HPRT1 POLR2A UBC RPL13A YWHAZ',
}
INH=['Sst','Pvalb','Vip','Lamp5','Sncg','Chandelier','Pax6','Sst Chodl','Lamp5 Lhx6']
EXC=['L2/3 IT','L4 IT','L5 IT','L6 IT','L5 ET','L6 CT','L6 IT Car3','L5/6 NP','L6b']
GLIA=['Astrocyte','OPC','Oligodendrocyte','Immune','Endothelial','VLMC & Perivascular']
CLASSES=INH+EXC+GLIA
PRIMARY={
 'Sst':['sintesis_GABA','vesiculas','plasticidad','energia','NAD_axon'],
 **{i:['sintesis_GABA','vesiculas','plasticidad','energia'] for i in ['Pvalb','Vip','Lamp5']},
 **{i:['receptor_GABA','receptor_SST','cloruro','vesiculas','plasticidad','energia','NAD_axon'] for i in ['L2/3 IT','L4 IT','L5 IT','L6 IT']},
 'Astrocyte':['captacion_glu','soporte_glial'],'Immune':['complemento']}
# La predicción de identidad excluye estos genes directos y los paneles de mecanismo
DROP=set('SST PVALB VIP LAMP5 LHX6 PAX6 CHODL SNCG CUX1 CUX2 RORB FEZF2 FOXP2 TLE4 CAR3 SLC17A7 GAD1 GAD2 SLC32A1 SOX6 RBFOX3'.split())|set(' '.join(PANEL.values()).split())
MARKERS='SST PVALB VIP LAMP5 LHX6 PAX6 CHODL SNCG CUX1 CUX2 RORB FEZF2 FOXP2 TLE4 CAR3 SLC17A7 GAD1 GAD2 SLC32A1 SOX6 RBFOX3 DLX1 DLX2 NPY CALB1 CALB2 RELN TAC1 KIT NOS1 GRIK1 ADARB2 NXPH1 ERBB4 SATB1 SATB2 PTHLH CXCL14 LHX8 VIPR2 SARM1 SLC25A27 MRPS15 IRGQ'.split()
