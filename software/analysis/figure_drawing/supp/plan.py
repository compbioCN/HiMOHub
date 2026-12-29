from catalogue import *

add("U", "clinical_and_agent_studies/review/public", "Agent29_")
add("I", "clinical_validation/interface/public")
for f in Path("aggregate").glob("*.tsv"):
    registry[f.stem] = f
keys = {
    "S2": "Pdensity Pmarker_source Pspecificity Pannotation_tests Pidentity Psame_tissue",
    "S12": "Ttissue_platform Tcontrols Ttransfers",
    "S18": "Ppc_disease Precurrent Pannotation_tests Pgene_pc Psingles Pgroups Pgoblet Pgoblet_genes",
    "X6": "Matlas Ppc_disease Mscreen Gtree",
    "X1": "Mexamples Mdistributions Mscreen Mmatched Mmatched_studies Msubtypes Msubtype_studies Mlineages Msubtype_arms",
    "S36": "Bscope Bcovariance Bspectrum Breplication Bweights Bfrozen Bspatial Bdecay Bserology Bextreme Bauc Bodds Bstability Bvisits Bbaseline Bconditional",
    "X2": "Gcoherence Gsummary Gcell_summary Gclinical Ginteractions Gtree Gcohorts",
    "S76": "Aatlas Aroster",
    "X3": "Kheat Kroster Kgenes Kcoupling Kmatchedgenes",
    "S48": "Rcounts Rarms Raverage Rcontrasts Rprofiles Rinteraction Rlong Rresponders Rscaled Rfractions",
    "S43": "Icoverage IpriorAffectedMixing Icells IcolonPairs Ishifts Iassociations IaverageR Ilesion IskinSeries Igenes IregionalN",
    "S62": "Ceffects Cdepth Cevidence Cnetwork Crisk Cmethyl CCpGs Cspace Crings",
    "S78": "Vcells Vvalidation Vcontrast Vskin Vtissue Vmarkers Vscope",
    "S39": "Fcoverage Fpaired Fsource",
    "S40": "Hcohorts Hpair_slopes Hpooled Hwithin Hsites Hfollowup Hsegment_transitions Hgroup_followup",
    "S52": "Qcounts Qeffects Qmatched Qlongitudinal Qserum Qgap Qprograms Dcontrasts Dfollow Dinteraction Dreference Dweights",
    "X4": "Edeviations Eweights Eauc Egain Eroc Eregional Eranks Egenes",
    "X5": "Egain Ematched Ematched_auc Ebudget Esampling",
    "S65": "Jfollow_counts Jhistory Jtx_history Jwithin Jfollow_genes",
    "X7": "Acontrasts Astudies Amembers Aweights Kcoupling KRNA Ksign Kroster Kgenes",
    "X8": "Kinjury Kblood Kbloodtests Krepeat Krepeatgenes Kmatchedgenes",
    "X9": "Eboxes Ediscordance Edistribution Egain Eauc Ematched Ematched_auc Eroc Elocal Ewithin_site Esite Ebudget",
    "S94": "Ymeans Ychange Ycolectomy Ycontrast Ylongitudinal Ygenes",
    "S95": "Uscores Upairs Utasks",
}
if __name__ == "__main__":
    for k, v in keys.items():
        for t in v.split():
            if t not in registry:
                print("Missing", k, t)
                continue
            a = read(t)
            print(k, t, len(a), " ".join(a.columns[:30]))
