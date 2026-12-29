/* links258 */
/* Registry-scoped bulk expression and gene-set analyses. */
(() => {
  'use strict';

  const sharedChip390 = {
    "terms": {
      "CD20": ["MS4A1", "KRT20"],
      "CD25": ["IL2RA", "ISG20"],
      "IL-20": ["IL17B", "IL20"],
      "IL-21": ["IL21", "IL22"],
      "IL-7": ["IL7", "LINC02605"],
      "MRP8": ["ABCC11", "ABCC8", "S100A8"],
      "PD 1": ["PDCD1", "RPL17", "RPL17-C18orf32", "SNCA", "SPATA2"],
      "PD-1": ["PDCD1", "RPL17", "RPL17-C18orf32"],
      "PD1": ["PDCD1", "SNCA", "SPATA2"]
    },
    "labels": {
      "ABCC11": ["ABC transporter C11", "85320"],
      "ABCC8": ["ABC transporter C8", "6833"],
      "IL17B": ["Interleukin 17B", "27190"],
      "IL20": ["Interleukin 20", "50604"],
      "IL21": ["Interleukin 21", "59067"],
      "IL22": ["Interleukin 22", "50616"],
      "IL2RA": ["IL-2 receptor α", "3559"],
      "IL7": ["Interleukin 7", "3574"],
      "ISG20": ["IFN-stimulated exonuclease", "3669"],
      "KRT20": ["Keratin 20", "54474"],
      "LINC02605": ["Long non-coding RNA", "112935892"],
      "MS4A1": ["B-cell antigen CD20", "931"],
      "PDCD1": ["PD-1 receptor · CD279", "5133"],
      "RPL17": ["Ribosomal protein L17", "6139"],
      "RPL17-C18orf32": ["Readthrough RNA", "100526842"],
      "S100A8": ["S100 protein A8", "6279"],
      "SNCA": ["α-Synuclein", "6622"],
      "SPATA2": ["Spermatogenesis associated 2", "9825"]
    }
  };
  const terms387 = {
    "alias": {
      "CCL-11": "CCL11",
      "CCL-17": "CCL17",
      "CCL-19": "CCL19",
      "CCL-2": "CCL2",
      "CCL-20": "CCL20",
      "CCL-21": "CCL21",
      "CCL-22": "CCL22",
      "CCL-3": "CCL3",
      "CCL-4": "CCL4",
      "CCL-5": "CCL5",
      "CCR-2": "CCR2",
      "CCR-5": "CCR5",
      "CCR-6": "CCR6",
      "CCR-7": "CCR7",
      "CD106": "VCAM1",
      "CD11B": "ITGAM",
      "CD11C": "ITGAX",
      "CD120A": "TNFRSF1A",
      "CD120B": "TNFRSF1B",
      "CD123": "IL3RA",
      "CD124": "IL4R",
      "CD125": "IL5RA",
      "CD126": "IL6R",
      "CD127": "IL7R",
      "CD129": "IL9R",
      "CD130": "IL6ST",
      "CD152": "CTLA4",
      "CD154": "CD40LG",
      "CD169": "SIGLEC1",
      "CD16A": "FCGR3A",
      "CD16B": "FCGR3B",
      "CD183": "CXCR3",
      "CD184": "CXCR4",
      "CD195": "CCR5",
      "CD196": "CCR6",
      "CD197": "CCR7",
      "CD206": "MRC1",
      "CD215": "IL15RA",
      "CD217": "IL17RA",
      "CD223": "LAG3",
      "CD273": "PDCD1LG2",
      "CD279": "PDCD1",
      "CD303": "CLEC4C",
      "CD31": "PECAM1",
      "CD32A": "FCGR2A",
      "CD32B": "FCGR2B",
      "CD366": "HAVCR2",
      "CD40L": "CD40LG",
      "CD45": "PTPRC",
      "CD54": "ICAM1",
      "CD56": "NCAM1",
      "CD62L": "SELL",
      "CD94": "KLRD1",
      "CTLA 4": "CTLA4",
      "CTLA-4": "CTLA4",
      "CXCL 10": "CXCL10",
      "CXCL-1": "CXCL1",
      "CXCL-10": "CXCL10",
      "CXCL-11": "CXCL11",
      "CXCL-12": "CXCL12",
      "CXCL-13": "CXCL13",
      "CXCL-2": "CXCL2",
      "CXCL-3": "CXCL3",
      "CXCL-5": "CXCL5",
      "CXCL-8": "CXCL8",
      "CXCL-9": "CXCL9",
      "CXCR-2": "CXCR2",
      "CXCR-3": "CXCR3",
      "CXCR-4": "CXCR4",
      "GCSF": "CSF3",
      "GM CSF": "CSF2",
      "GM-CSF": "CSF2",
      "GMCSF": "CSF2",
      "ICAM-1": "ICAM1",
      "IFN BETA": "IFNB1",
      "IFN GAMMA": "IFNG",
      "IFN Β": "IFNB1",
      "IFN Γ": "IFNG",
      "IFN-ALPHA-2": "IFNA2",
      "IFN-BETA": "IFNB1",
      "IFN-GAMMA": "IFNG",
      "IFN-Α-2": "IFNA2",
      "IFN-Α2": "IFNA2",
      "IFN-Β": "IFNB1",
      "IFN-Γ": "IFNG",
      "IFNALPHA2": "IFNA2",
      "IFNBETA": "IFNB1",
      "IFNGAMMA": "IFNG",
      "IFNΑ2": "IFNA2",
      "IFNΒ": "IFNB1",
      "IFNΓ": "IFNG",
      "IL 1 ALPHA": "IL1A",
      "IL 1 BETA": "IL1B",
      "IL 1 Α": "IL1A",
      "IL 1 Β": "IL1B",
      "IL 1-ALPHA": "IL1A",
      "IL 1-BETA": "IL1B",
      "IL 1-Α": "IL1A",
      "IL 1-Β": "IL1B",
      "IL 10": "IL10",
      "IL 11": "IL11",
      "IL 12A": "IL12A",
      "IL 12B": "IL12B",
      "IL 13": "IL13",
      "IL 15": "IL15",
      "IL 16": "IL16",
      "IL 17 A": "IL17A",
      "IL 17-A": "IL17A",
      "IL 17A": "IL17A",
      "IL 17B": "IL17B",
      "IL 17C": "IL17C",
      "IL 17D": "IL17D",
      "IL 17F": "IL17F",
      "IL 17RA": "IL17RA",
      "IL 18": "IL18",
      "IL 19": "IL19",
      "IL 1A": "IL1A",
      "IL 1ALPHA": "IL1A",
      "IL 1B": "IL1B",
      "IL 1BETA": "IL1B",
      "IL 1RN": "IL1RN",
      "IL 1Α": "IL1A",
      "IL 1Β": "IL1B",
      "IL 2": "IL2",
      "IL 22": "IL22",
      "IL 23A": "IL23A",
      "IL 23R": "IL23R",
      "IL 24": "IL24",
      "IL 25": "IL25",
      "IL 26": "IL26",
      "IL 3": "IL3",
      "IL 31": "IL31",
      "IL 32": "IL32",
      "IL 33": "IL33",
      "IL 34": "IL34",
      "IL 37": "IL37",
      "IL 4": "IL4",
      "IL 4R": "IL4R",
      "IL 5": "IL5",
      "IL 6": "IL6",
      "IL 6R": "IL6R",
      "IL 7R": "IL7R",
      "IL 8": "CXCL8",
      "IL 9": "IL9",
      "IL-1 ALPHA": "IL1A",
      "IL-1 BETA": "IL1B",
      "IL-1 Α": "IL1A",
      "IL-1 Β": "IL1B",
      "IL-1-ALPHA": "IL1A",
      "IL-1-BETA": "IL1B",
      "IL-1-Α": "IL1A",
      "IL-1-Β": "IL1B",
      "IL-10": "IL10",
      "IL-11": "IL11",
      "IL-12A": "IL12A",
      "IL-12B": "IL12B",
      "IL-13": "IL13",
      "IL-15": "IL15",
      "IL-16": "IL16",
      "IL-17 A": "IL17A",
      "IL-17-A": "IL17A",
      "IL-17A": "IL17A",
      "IL-17B": "IL17B",
      "IL-17C": "IL17C",
      "IL-17D": "IL17D",
      "IL-17F": "IL17F",
      "IL-17RA": "IL17RA",
      "IL-18": "IL18",
      "IL-19": "IL19",
      "IL-1A": "IL1A",
      "IL-1ALPHA": "IL1A",
      "IL-1B": "IL1B",
      "IL-1BETA": "IL1B",
      "IL-1RN": "IL1RN",
      "IL-1Α": "IL1A",
      "IL-1Β": "IL1B",
      "IL-2": "IL2",
      "IL-22": "IL22",
      "IL-23A": "IL23A",
      "IL-23R": "IL23R",
      "IL-24": "IL24",
      "IL-25": "IL25",
      "IL-26": "IL26",
      "IL-3": "IL3",
      "IL-31": "IL31",
      "IL-32": "IL32",
      "IL-33": "IL33",
      "IL-34": "IL34",
      "IL-37": "IL37",
      "IL-4": "IL4",
      "IL-4R": "IL4R",
      "IL-5": "IL5",
      "IL-6": "IL6",
      "IL-6R": "IL6R",
      "IL-6RA": "IL6R",
      "IL-6RB": "IL6ST",
      "IL-7R": "IL7R",
      "IL-8": "CXCL8",
      "IL-9": "IL9",
      "IL1 ALPHA": "IL1A",
      "IL1 BETA": "IL1B",
      "IL1 Α": "IL1A",
      "IL1 Β": "IL1B",
      "IL1-ALPHA": "IL1A",
      "IL1-BETA": "IL1B",
      "IL1-Α": "IL1A",
      "IL1-Β": "IL1B",
      "IL17 A": "IL17A",
      "IL17-A": "IL17A",
      "IL1ALPHA": "IL1A",
      "IL1BETA": "IL1B",
      "IL1Α": "IL1A",
      "IL1Β": "IL1B",
      "IL23P19": "IL23A",
      "IL8": "CXCL8",
      "INTERFERON GAMMA": "IFNG",
      "INTERFERON Γ": "IFNG",
      "INTERFERON-GAMMA": "IFNG",
      "INTERFERON-Γ": "IFNG",
      "INTERFERONGAMMA": "IFNG",
      "INTERFERONΓ": "IFNG",
      "INTERLEUKIN 10": "IL10",
      "INTERLEUKIN 13": "IL13",
      "INTERLEUKIN 18": "IL18",
      "INTERLEUKIN 2": "IL2",
      "INTERLEUKIN 33": "IL33",
      "INTERLEUKIN 4": "IL4",
      "INTERLEUKIN 6": "IL6",
      "INTERLEUKIN 7": "IL7",
      "IP 10": "CXCL10",
      "IP-10": "CXCL10",
      "IP10": "CXCL10",
      "LAG 3": "LAG3",
      "LAG-3": "LAG3",
      "MCP-1": "CCL2",
      "MCP1": "CCL2",
      "MCSF": "CSF1",
      "MRP14": "S100A9",
      "PD L1": "CD274",
      "PD L2": "PDCD1LG2",
      "PD-L1": "CD274",
      "PD-L2": "PDCD1LG2",
      "PDCD1LG1": "CD274",
      "PDL1": "CD274",
      "PDL2": "PDCD1LG2",
      "RANTES": "CCL5",
      "S100-A8": "S100A8",
      "S100-A9": "S100A9",
      "SDF1": "CXCL12",
      "TGF-BETA1": "TGFB1",
      "TGF-BETA2": "TGFB2",
      "TGF-BETA3": "TGFB3",
      "TGF-Β1": "TGFB1",
      "TGF-Β2": "TGFB2",
      "TGF-Β3": "TGFB3",
      "TGFBETA1": "TGFB1",
      "TGFBETA2": "TGFB2",
      "TGFBETA3": "TGFB3",
      "TGFΒ1": "TGFB1",
      "TGFΒ2": "TGFB2",
      "TGFΒ3": "TGFB3",
      "TIM 3": "HAVCR2",
      "TIM-3": "HAVCR2",
      "TIM3": "HAVCR2",
      "TNF ALPHA": "TNF",
      "TNF Α": "TNF",
      "TNF-ALPHA": "TNF",
      "TNF-Α": "TNF",
      "TNFA": "TNF",
      "TNFALPHA": "TNF",
      "TNFR1": "TNFRSF1A",
      "TNFR2": "TNFRSF1B",
      "TNFΑ": "TNF",
      "TUMOR NECROSIS FACTOR": "TNF",
      "VCAM-1": "VCAM1"
    },
    "display": {
      "RPL17-C18ORF32": "RPL17-C18orf32"
    },
    "groups": {
      "CALPROTECTIN": ["S100A8", "S100A9"],
      "CD-16": ["FCGR3A", "FCGR3B"],
      "CD-32": ["FCGR2A", "FCGR2B", "FCGR2C"],
      "CD16": ["FCGR3A", "FCGR3B"],
      "CD20": ["MS4A1", "KRT20"],
      "CD25": ["IL2RA", "ISG20"],
      "CD32": ["FCGR2A", "FCGR2B", "FCGR2C"],
      "IFN": ["IFNG", "IFNB1", "IFNA1", "IFNA2", "IFNL1", "IFNL2", "IFNL3", "IFNA10", "IFNA13", "IFNA14", "IFNA16", "IFNA17", "IFNA21", "IFNA4", "IFNA5", "IFNA6", "IFNA7", "IFNA8", "IFNE", "IFNK", "IFNL4", "IFNW1"],
      "IFN ALPHA": ["IFNA1", "IFNA2", "IFNA4", "IFNA5", "IFNA6", "IFNA7", "IFNA8", "IFNA10", "IFNA13", "IFNA14", "IFNA16", "IFNA17", "IFNA21"],
      "IFN LAMBDA": ["IFNL1", "IFNL2", "IFNL3", "IFNL4"],
      "IFN Α": ["IFNA1", "IFNA2", "IFNA4", "IFNA5", "IFNA6", "IFNA7", "IFNA8", "IFNA10", "IFNA13", "IFNA14", "IFNA16", "IFNA17", "IFNA21"],
      "IFN Λ": ["IFNL1", "IFNL2", "IFNL3", "IFNL4"],
      "IFN-ALPHA": ["IFNA1", "IFNA2", "IFNA4", "IFNA5", "IFNA6", "IFNA7", "IFNA8", "IFNA10", "IFNA13", "IFNA14", "IFNA16", "IFNA17", "IFNA21"],
      "IFN-LAMBDA": ["IFNL1", "IFNL2", "IFNL3", "IFNL4"],
      "IFN-Α": ["IFNA1", "IFNA2", "IFNA4", "IFNA5", "IFNA6", "IFNA7", "IFNA8", "IFNA10", "IFNA13", "IFNA14", "IFNA16", "IFNA17", "IFNA21"],
      "IFN-Λ": ["IFNL1", "IFNL2", "IFNL3", "IFNL4"],
      "IFNA": ["IFNA1", "IFNA2", "IFNA4", "IFNA5", "IFNA6", "IFNA7", "IFNA8", "IFNA10", "IFNA13", "IFNA14", "IFNA16", "IFNA17", "IFNA21"],
      "IFNALPHA": ["IFNA1", "IFNA2", "IFNA4", "IFNA5", "IFNA6", "IFNA7", "IFNA8", "IFNA10", "IFNA13", "IFNA14", "IFNA16", "IFNA17", "IFNA21"],
      "IFNL": ["IFNL1", "IFNL2", "IFNL3", "IFNL4"],
      "IFNΑ": ["IFNA1", "IFNA2", "IFNA4", "IFNA5", "IFNA6", "IFNA7", "IFNA8", "IFNA10", "IFNA13", "IFNA14", "IFNA16", "IFNA17", "IFNA21"],
      "IFNΛ": ["IFNL1", "IFNL2", "IFNL3", "IFNL4"],
      "IL 1": ["IL1A", "IL1B"],
      "IL 12": ["IL12A", "IL12B"],
      "IL 17": ["IL17A", "IL17B", "IL17C", "IL17D", "IL25", "IL17F"],
      "IL 23": ["IL23A", "IL12B", "IL37"],
      "IL-1": ["IL1A", "IL1B"],
      "IL-12": ["IL12A", "IL12B"],
      "IL-17": ["IL17A", "IL17B", "IL17C", "IL17D", "IL25", "IL17F"],
      "IL-20": ["IL17B", "IL20"],
      "IL-21": ["IL21", "IL22"],
      "IL-23": ["IL23A", "IL12B", "IL37"],
      "IL-7": ["IL7", "LINC02605"],
      "IL1": ["IL1A", "IL1B"],
      "IL12": ["IL12A", "IL12B"],
      "IL17": ["IL17A", "IL17B", "IL17C", "IL17D", "IL25", "IL17F"],
      "IL23": ["IL23A", "IL12B", "IL37"],
      "INTERFERON ALPHA": ["IFNA1", "IFNA2", "IFNA4", "IFNA5", "IFNA6", "IFNA7", "IFNA8", "IFNA10", "IFNA13", "IFNA14", "IFNA16", "IFNA17", "IFNA21"],
      "INTERFERON-ALPHA": ["IFNA1", "IFNA2", "IFNA4", "IFNA5", "IFNA6", "IFNA7", "IFNA8", "IFNA10", "IFNA13", "IFNA14", "IFNA16", "IFNA17", "IFNA21"],
      "MRP8": ["ABCC11", "ABCC8", "S100A8"],
      "PD 1": ["PDCD1", "RPL17", "RPL17-C18ORF32", "SNCA", "SPATA2"],
      "PD-1": ["PDCD1", "RPL17", "RPL17-C18ORF32"],
      "PD1": ["PDCD1", "SNCA", "SPATA2"],
      "S100A8-A9": ["S100A8", "S100A9"],
      "S100A8-S100A9": ["S100A8", "S100A9"],
      "S100A8/A9": ["S100A8", "S100A9"],
      "S100A8/S100A9": ["S100A8", "S100A9"],
      "TGF BETA": ["TGFB1", "TGFB2", "TGFB3"],
      "TGF Β": ["TGFB1", "TGFB2", "TGFB3"],
      "TGF-BETA": ["TGFB1", "TGFB2", "TGFB3"],
      "TGF-Β": ["TGFB1", "TGFB2", "TGFB3"],
      "TGFB": ["TGFB1", "TGFB2", "TGFB3"],
      "TGFBETA": ["TGFB1", "TGFB2", "TGFB3"],
      "TGFΒ": ["TGFB1", "TGFB2", "TGFB3"],
      "钙卫蛋白": ["S100A8", "S100A9"]
    }
  };
  const keys248 = new Set(["m755_c53229abb2d1", "m756_f304140cbe52", "m757_c60fd37e7343", "m757_19fa02ca3aec", "m767_31ed59ee674a", "m808_39fe2da5167d", "m760_4bd48137c2a0", "m761_5d3c63494075", "m777_31ca7376246a", "m786_17fd4a69d060", "m787_7119a6c25257", "m792_9fbced98b1e4", "m820_f10da3be58e0", "m821_2e78fe28d10b", "m834_cf4f5c2e08f6", "m840_0626e771b113", "m842_43e712a499e3", "m864_599bfee52ccc", "m865_9a87e933aae8", "m881_d1058c633c59", "m882_21720c719fae", "m885_7d825eff6b53", "m895_f744dac4ea10", "m901_4dc03a735800", "m902_29be343fc30e", "m903_ac68e07f76d9", "m907_5287e6d45165", "m913_cc0c4cc584f0", "m924_ce8ede537d6c", "m934_b37920b71d09", "m942_9d55f7e4db98", "m943_2d15cd92ccdc", "m948_89f29dd9f744", "m958_535998de4826", "m961_86b66d32ca85", "m962_09edbbd8c21f", "m974_6303e43d97ff", "m1005_49d8b1db8a65", "m1026_43ef74fa47dd", "m1038_21fa03ad9b32", "m1058_22c9dc65b42f", "m1063_65db9c45b258", "m1076_5941d88a3188", "m1139_f5ee28563ce9", "m1172_d394354978c6", "m1176_adb6c2ea939a", "m1198_dd4c4672bb24", "m1213_45b728e197c4", "m1243_1e2b34f925b7", "m1264_4a4faa4c065a", "m1272_f1fcd7e5bf40", "m1279_0019450fea7c", "m1293_e9cdcdbcb060", "m1298_ff889e3737be", "m1308_58485977dc11", "m1320_01705f5e0972", "m1327_7bb6f3f8c39e", "m1333_3191c0c9d818", "m1349_407f20de72bd", "m1386_fc1c26855144", "m1391_d438531894ac", "m1394_3e6d73df9eab", "m1399_d187d4562ffa", "m1400_46312890ad94", "m1401_39e87a6a2c5f", "m1408_f2e794941e51", "m1428_4b44f68e576c", "m1431_61768d71e580", "m1453_a3b1869cf9cd", "m1470_cda98648f07f", "m1480_0f4bac7b6d4b", "m1498_a64b2efb43b9", "m917_43e36c901327", "m1108_fe7bd479bc3f", "m822_bb199f13739a", "m1173_508ab010e3ac", "m1278_a20e996447f1", "m1395_cd95f92e111b", "m1430_6249c1b32313", "m1304_831ac7a06080", "m1200_6207b065c25d", "m1259_3faed4c699c6", "m1269_5f2f983276ec", "m1384_2089eab44f84", "m879_d07c3a3deefc", "m1022_c66d38f282ba", "m1072_a3dc9631aabf", "m1185_cf3a466b872c", "m1460_ff241452c907", "m779_8fdd0fe68a65", "m825_27cad0069704", "m837_fd081e78d384", "m846_9743526b7509", "m870_167a1eec45a1", "m880_d7109c814004", "m1068_2a8334ec04be", "m1069_8a437666f95a", "m1197_e3507dc20dbd", "m1246_f14127e41606", "m1255_03ba7c4d66b9", "m1290_382b0f434773", "m1322_f97a9ab59a93", "m1412_66614682dae7", "m1419_04134891a7a1", "m1420_bf376493ee08", "m1421_ff0ee9864234", "m1440_16d236ff90c9", "m1468_7897f230b2b2", "m1469_5406b1c46db9", "m1476_459995c144cf", "m1483_7d5314cd2744", "m1142_8978b0921c6d", "m1195_b9b3b947267f", "m888_b80375eab9ff", "m815_a0ede093ffc9", "m832_44e7f20c0f2d", "m904_0d6e1ccbab5f", "m965_991cf72ebbcf", "m982_f473f4d12045", "m1031_7cc2ece29571", "m1417_d91ab3046e7e", "m829_df1c802e6830", "m830_4b748e139fd7", "m947_3a93bb4aa6ee", "m1001_9dfd6bcaa381", "m1357_4b56cd48b8ca", "m1379_890169589385", "m1380_3ac79cda986f", "m1381_5c401eb6fb9a", "m1382_34ce1292bae2", "m789_df435d2df672", "m1313_e7e7e0360ec5", "m1389_89976973a526", "m1448_7685cab0da01", "m768_80190c442e46", "m768_d1d15f537747", "m910_3d1d7644b1da", "m1215_b866a70da492", "m1247_6b86d352bd12", "m1249_ab4428c1fba7", "m1271_2a2d8a9d29fe", "m1314_b00034a45329", "m1321_bc425cec4a17", "m1328_c4af8951236e", "m1332_fc1d5002d836", "m1356_598969c32435", "m1360_ef90a326242a", "m1365_84a13fc34e6b", "m1424_9f3f8f807cc9", "m1484_81cd738d8e03", "m1340_779a103b345d", "m1248_e4d73f879f9a", "m1174_e98b0657d13b", "m1187_21fbd4978379", "m1200_a9ae5ac8cc1e", "m1269_a81f4cb211f3", "m1237_339ba88281c2", "m1193_5497f0a80ed7", "m845_d1632ecacb06", "m849_d47aaf5cd748", "m852_43ee3709c472", "m858_c30062ba8965", "m952_93ced48a62c8", "m1033_282db4494719", "m1296_5e75eb7064b8", "m1297_e752769f78d3", "m1475_b151a7d43217", "m1496_a52dfe28bcee", "m1501_4b48125036d2", "m1324_f5672c61d40d", "m802_62894f61e225", "m813_ade17996453d", "m1239_d89efdde9a6e", "m1291_29fe05f8043e", "m1334_77512616d75c", "m1335_b6f806d20843", "m1263_72ba6dcf2457", "m1199_aa1ebc138bc4", "m1302_664f80d25421", "m1220_a94fee25efcf", "m1067_7430a601079f", "m1227_f103b9c506d8", "m1228_86d9c1809066", "m1229_4a18afa9ba72", "m1230_478fe7158a97", "m1396_5dfed20f65db", "m1373_e2c73a6a1cc4", "m1285_8c147d7c9f84", "m762_f8ccc661e511", "m807_0141c9348eba", "m810_507133648efe", "m925_2cfc633f6ec8", "m1004_38f420c9ca47", "m1060_5ce621bd6699", "m1164_952338e69dc4", "m1355_bcf8df6904bd", "m1457_e7edaa896c91", "m920_ae34918d631d", "m1323_e516fee13e12", "m1375_00a7b596ff19", "m1478_b1b9831e54b5", "m1493_cd936fcc566e", "m1251_1b0bfbd0781f", "m1252_bba0a21482db", "m1444_245aca68def0", "m784_f123e8256f15", "m811_3a7e4e366535", "m1261_d96bdbe081d0", "m781_246619adf1e1", "m833_14896cf46227", "m918_28bf00db84a1", "m1104_514ba8a5c9e2", "m1249_9c457bc1485b", "m1437_7b7ee2a6fe12", "m1073_700da58c89f0", "m1159_66cf5eade0ee", "m758_9b674db5694a", "m1326_278760ccf2be", "m1283_b6d8219128bf", "m973_bfadaff13854", "m1283_46959577f96e", "m793_4c9a6b52bb76", "m785_5a1ebb7e715b", "m884_909076b3b6de", "m893_917f704fbeac", "m911_0532ee52a1b6", "m914_99be4672d219", "m938_27148a7c8919", "m939_cfc85782756c", "m941_b153f673858e", "m945_14ea5daa441d", "m949_f50597951281", "m954_2d5adac1ef73", "m971_f4b3452d5453", "m975_31fabc27b254", "m1002_da178c3953e2", "m1003_f8b0df677495", "m1023_38bb201559fa", "m1041_241344a96514", "m1101_fd03b1accf3a", "m1154_f5a235d8b5ec", "m1471_245ab0ca8242", "m1472_829bf6147004", "m1473_517c87cf4d8d", "m1285_77120471fd39", "m874_d37a0d69fbcd", "m876_c989bea37fde", "m899_5ba4f5fa68d4", "m928_fc914e7f5627", "m937_489e23d06655", "m946_95b8f72a2b07", "m1054_204efc680261", "m1121_57c50243ddaf", "m1418_dd7c6fb4c758", "m1432_f45eb48799b6", "m900_f552924bf89b", "m1467_0a22be871444", "m1456_08e2b50b82a4", "m1339_d6f0fa794aac", "m1462_c0bc88f055c4", "m988_ff34fce20f96", "m1442_b3ed4f9af003", "m1452_5585113bfc79", "m1492_1d9be1757e5c", "m1505_f15b030fefa5", "m1506_5b215240c888", "m1464_c35812cef2af", "m1505_4edbebfccf3f", "m1506_ef5bf0c47427", "m1398_ecd8a82693e7", "m878_aa21992ce328", "m1369_c094ed9b0fc3", "m1366_a640176abfc2", "m1147_3854ea540973", "m905_1db8e8746c90", "m1110_fd713aadf992", "m795_ef28e908fcb9", "m816_9af52de4e846", "m817_82045f1f41b2", "m1029_1e924b1c5781", "m1030_bb7b9d999322", "m1157_db3a049f167c", "m1383_62cb5e9671b7", "m1441_a551a4b0c7b9", "m1459_575c3788d9e4", "m1141_c9da0b935182", "m1201_2d201ab6787b", "m1377_ceeb1eb80bc4", "m908_fc3e942f3e71", "m1378_d936123de2bd", "m1405_1ae95264caa6", "m1387_8f7ea7bd7547", "m1393_2d680be187cf", "m986_187c5f6a1538", "m1494_00a5216253c5", "m1407_54d4348367ea", "m892_047a61348219", "m439_d43dbb5fd9a4", "m796_63c691348ed8", "m860_67b5f1761449", "m1010_4865d07cc93f", "m1032_67ec6c52fa57", "m1035_b59e4292d42a", "m1037_3b8190d3ef3f", "m1066_d0ca44d8f67b", "m1088_02f90688c037", "m1103_8b1015066edd", "m1109_8a20b3094635", "m1117_7eb12d600282", "m780_90ea4a10985d", "m912_f7f288ce2c5d", "m803_aaf56f92ef82", "m1057_462d0abd6026", "m1071_04250eacb2e5", "m1451_d35f4c715264", "m877_d2b48181187f", "m1508_19e7935c0b9b", "m836_4bdb37bdf8ab", "m1490_3ace23b371d8", "m871_27d59056381b", "m872_a7e729199ede", "m991_7f89777bddce", "m1474_eae2a2751261", "m1482_8de17494603c", "m798_a9dcae548ead", "m799_dbef289b91af", "m1489_c7b3499bc070", "m1495_c6d9b94bf714", "m827_8ca4e813553d", "m921_55f92cf3d446", "m922_b94c232fc816", "m997_61e4d4adb301", "m999_5b1696349fc1", "m1048_fbcb703ef76d", "m1051_3ecc158381b5", "m1052_4025500b54ac", "m1065_fe1514080932", "m1070_2f39d19885d5", "m1089_65e885f42ee0", "m1095_2cf46cb8f69d", "m1111_08a0c9c84bb8", "m1122_704c4fd12f5d", "m1134_ee40f5b40c9e", "m814_7d373a5b85a2", "m826_6208b824a6d7", "m853_b8cb9a73f3da", "m935_f31b0b3eebef", "m944_35f2e7c2e8d5", "m957_c6c1e161236e", "m966_ccf75b147961", "m972_38ac3eff7c39", "m974_935a3ccd4e66", "m993_37de633e4567", "m1024_5417f989191b", "m1043_f4a75cc200bb", "m1082_abd674460766", "m1092_51ebbfb9e90b", "m788_f13acb4963fa", "m798_fc08e56d95c4", "m799_ce8db7699d61", "m805_cb484e93bb79", "m1115_76c6685b7bdd", "m863_5d5ce922c245", "m1282_9a16514d5ab8", "m868_a03d743eedf4", "m980_a62d54091b94", "m1310_5fa117eac04b", "m1124_2b72d79365e0", "m873_6b1ff4768748", "m875_6f298b753204", "m1209_3ba35cb4a957", "m1479_c7a42bdb509e", "m953_41b2c020ea4b", "m959_61bd892bdf50", "m1209_074e9bca559a", "m1218_3f963ae54b48", "m1479_f3253d455197", "m1218_8654093f5606", "m1008_a3ac6aaa5382", "m1021_afcb82c88f1b", "m819_d54172c60192", "m1016_fff5bfd6c596", "m1114_9090c8a28431", "m1288_b03042fce0b5", "m1209_c625c7cac42c", "m1218_5126a2fae69a", "m1479_b7bc66d45c51", "m1211_2ff98707761e", "m1209_3e61707581fb", "m1479_f14db6c8ffc2", "m1018_c1d4ae4aad52", "m1211_1ef4f430c70b", "m1036_70ec9aad7235", "m1081_aef225f2c4cf", "m1096_66f125fdac39", "m1133_8105a719a198", "m1236_237c3a5ada05", "m1151_955e6f0a5519", "m1162_88fd1d6ef2d8", "m1167_fc427af55794", "m1019_2b03a3f67b2b", "m1074_ab99d7cf0270", "m1084_a917bf8f9636", "m1135_43887aafc4d0", "m1156_779d8ac3cf87", "m1159_1b08c607f7c3", "m1175_31009296ce1c", "m1177_294a5b62e723", "m1238_dc64963d4aeb", "m1275_39019aa7b955", "m1284_a011e1271bd5", "m1392_cd75b851f215", "m1410_c6e2c38d65db", "m887_051fe253bd4c", "m1325_796f026f0377", "m1359_e795ffc9fb52", "m1205_0befe1d4abbd", "m1362_162c492a0dcd", "m951_794fc34556f3", "m859_c3974e525f7a", "m1100_af8c4a559cbb", "m1142_e2c9014f32bd", "m1180_104b5e6a5ff5", "m1277_a9f8e73b29b6", "m1413_0099e2ca74a1", "m1080_bf44b6753d4d", "m1345_b3883c8cb76d", "m898_78c379b24145", "m1118_928d19f79b29", "m1119_8eb7b818123b", "m1120_8653df45e636", "m754_570c9fddc24a", "m764_0a0d60e1bb92", "m765_5186702c177f", "m771_e0f74e23ab07", "m776_1a08c0ad9b5e", "m778_7248d6c2ba61", "m791_22da7e8c62b2", "m794_9f987d6fd24e", "m801_58482edc08b8", "m809_2f4ec537be7f", "m812_aeedb50fd9d5", "m824_9f7af94c6056", "m828_37648fc7ced6", "m835_4469913618cc", "m838_d7ff26477ef8", "m839_1ed156b53dd0", "m851_b42fef85142c", "m855_8053f59ec474", "m856_592eeedadad6", "m857_93b35a0ebf03", "m861_bb4c4880c594", "m862_2bdc663d6920", "m869_8bf3fc37d462", "m889_d006de4572e9", "m896_183ff9ec34f4", "m906_e36648f50fde", "m909_1064bdf12d4e", "m916_9b2d32ee44b5", "m926_26a725f5ac3f", "m927_f00a1c027137", "m929_b4931c3937f6", "m930_493f3e2c980d", "m931_9aa47f1e679d", "m932_0e180e8c0546", "m933_f4fe0a84c711", "m936_db186af75acb", "m956_3c60c8889eb2", "m967_715308872ecb", "m968_84d4e8ad882b", "m970_0b89db5166a7", "m977_a2988f42f9eb", "m979_e2128aba1cc2", "m981_462097b6e844", "m984_41370ca6aa07", "m985_764de748a5e1", "m987_8a32dd045767", "m994_ded196ff0dab", "m995_47c7fe8764e3", "m998_8f55ec606fbf", "m1000_e7905af555f0", "m1009_a4278fc51d60", "m1011_b7d9a3b547d3", "m1027_3521ac225a61", "m1034_2acf8826b8ce", "m1039_2156f5bc86cb", "m1044_869b1b24d816", "m1053_a34a0c7dfcbf", "m1055_836374be38fc", "m1059_96370289f6cb", "m1061_ef5563f42c07", "m1075_be3cb2706cb8", "m1077_786a2bf9061f", "m1078_15c4a08bc09d", "m1079_37f2e1542499", "m1083_75117efc4778", "m1085_2385c63f9cae", "m1086_92c07dc5474d", "m1093_b3d7ffbcdd2e", "m1094_3ac923d02c27", "m1097_147394139980", "m1098_0a7884c0bd95", "m1102_ce478958a260", "m1105_71384a12331a", "m1106_712f1d336af7", "m1112_b8987521e020", "m1123_e8fb38a32a25", "m1125_2c04c62cab82", "m1127_e3b285eaad5f", "m1128_aaf706dbc85b", "m1129_a53f8a3c393e", "m1137_81877ce0760c", "m1140_51fb00b3b222", "m1149_1e16923d9e5f", "m1152_a1427f8af237", "m1153_219d5d98f564", "m1160_b2a63876f494", "m1165_d845d4c7f927", "m1170_2659671e02f0", "m1171_b1b337849149", "m1184_c18511eb0044", "m1188_732370185941", "m1190_a29eb7038115", "m1191_59e894c8aeb0", "m1192_fcb1ca0f1710", "m1196_634644028106", "m1203_16c8bfa5582f", "m1204_c4dac6b8c0f7", "m1207_26d0e23367df", "m1208_d31fc01fddd3", "m1212_d2599890694e", "m1214_cc1a37a8feaf", "m1217_f00255557152", "m1219_3d018d482c49", "m1223_d6098ac39cd7", "m1225_8e7f6c123e06", "m1226_77569fae791e", "m1231_eb7d77e18e74", "m1232_212ecc5012a9", "m1233_963c82990271", "m1234_f27a3ae91a45", "m1240_9880e2208d7e", "m1244_178ab2ccd363", "m1257_49aba8edfc9d", "m1258_008b8c3f7ced", "m1262_0cb892bd2509", "m1273_df6757d11b10", "m1274_407fc0aa5c11", "m1280_ffb7ea514207", "m1286_8303d2b8a637", "m1292_3c96c82b7623", "m1294_6c1a770fc947", "m1299_eaf5c3436272", "m1301_1bd8864adb03", "m1305_8d72a60f4a07", "m1306_ffddf7da3df0", "m1316_63915cefec59", "m1318_923500edaaba", "m1319_f22ffff5870b", "m1330_aa8727058220", "m1337_2fac06f4c025", "m1342_ad73f92353f0", "m1344_5042b14b7a4d", "m1346_202e7e27edea", "m1348_9b4e4a6c515a", "m1350_2d42adbff40b", "m1351_af86e1fc2cf8", "m1353_ee482a802df4", "m1354_796a99d7d8ce", "m1358_c8292fbf10e1", "m1363_c3c1fef6cb9c", "m1364_e1e0b06689b9", "m1374_96d66cd25117", "m1376_abed42250cc2", "m1390_cb956c8934ce", "m1397_4948007d188e", "m1402_526a90ab0152", "m1403_f3263098969e", "m1404_f32087d7715c", "m1409_524933ad2995", "m1414_6b8ec1a21d37", "m1422_a1c979fc8666", "m1429_404904525eed", "m1433_300dc6f6b277", "m1435_65576a801e6e", "m1438_371900999274", "m1445_b341fddec8b9", "m1447_1d5aeb29613c", "m1450_8f4c740b1236", "m1458_8a32b4919719", "m1461_13d2cc4a89d8", "m1463_899aad055ee2", "m1465_674cfbd3adc1", "m1466_8ff0fb530b14", "m1485_ee03aa0d3448", "m1486_9d86a2d4e043", "m1487_f6e6b652016b", "m1488_c67eb757c773", "m1491_210ff90769ea", "m1497_16a893c58cf1", "m1500_202635408767", "m1503_00c7ff5f4c0a", "m1507_03601d18cc07", "m759_6d697bc193b4", "m759_b3e33b2b2a80", "m797_7d3003fe56e5", "m823_8f332a72da6a", "m940_23d9a8cde9ca", "m964_65a46b812473", "m969_88822380e48f", "m976_be3fa7480a16", "m995_3fde725c905c", "m1013_ea4dc6ca080c", "m1014_4dbdb72e8a52", "m1047_d8b4b3055d51", "m1062_c40ca4d49da9", "m1163_a24fbcf1d06a", "m1295_52c827c5610b", "m1352_8c3e8a0bf3de", "m1406_1e99714484b5", "m1426_0f6c91d6a115", "m782_a63746e1c10b", "m804_0010f22ba36b", "m1499_5e328e6b1a77", "m1455_b897a8cce6ae", "m983_ebf34b524d87", "m1099_d0f1ee49326c", "m763_2b5b2c438ee3", "m847_f7e512eb3531", "m923_37008f60b3ed", "m963_3d39db5cfda9", "m989_54e007eef259", "m990_0a31dcd50d3f", "m1045_5c68ab8863fc", "m1058_4bb8ce632ac5", "m1087_6f7ed84fbfdd", "m1253_1e7705bb54c3", "m1268_7bd72c8c1406", "m897_b658d133dc93", "m1138_245a37785f1b", "m766_6651e9fa7822", "m783_0da43942dd49", "m806_30c33d11f178", "m850_f7ab8aa93d0d", "m886_f0fe3621af3a", "m950_29533b3928df", "m955_7cf060e080f8", "m992_66e13e74d52d", "m996_9ff05b6f6d7a", "m1017_00158391a878", "m1040_64764d284d11", "m1049_a446f3a23dd3", "m1056_985a878b4f36", "m1107_6b680bf5ca7e", "m1113_1324cc8a1e20", "m1132_579c98ca6943", "m1146_060c6c92ed60", "m1148_5c433cedcd18", "m1150_9a4fc56cfe78", "m1161_2f06cd76043b", "m1169_d955be1cc609", "m1183_7873d0258145", "m1189_4bd8b5dca9c2", "m1202_008df3bd2822", "m1210_7d7619512676", "m1216_edbf43e733d5", "m1221_ed64a4226f67", "m1222_a7c63796c831", "m1235_9737daa68668", "m1241_13a76fb19bbd", "m1254_338a9879d29c", "m1260_7eda20773221", "m1270_b839a0282b64", "m1276_5b41264a17cc", "m1281_82cb5063e33f", "m1287_22afc80a89b8", "m1315_6ddc47228342", "m1336_ff8f2d4ea3c7", "m1347_488b2cf190d0", "m1368_1ed41b6e7316", "m1370_092ec6b57592", "m1371_73d2756311e2", "m1388_99e40f7db64f", "m1416_41a922129a77", "m1443_2c3997736eee", "m1454_85562b1e8f18", "m1464_05af3718bd7c", "m1502_ffc813f4df0e", "m1131_31039c698add", "m866_179ac5f6e87e", "m960_3be516b08312", "m978_e11cba6ed9a2", "m1020_e61e9c57166b", "m1028_e9b6e8552663", "m1090_995f7c3fb407", "m1145_7220a0489c65", "m1168_85fb3377723a", "m1178_1a6243290290", "m1206_5e9aee08f45f", "m1245_661e70d8a474", "m1256_e8a169762f01", "m1261_f1c24acebd9e", "m1271_dedb79ac4ab0", "m1312_0035bc50c2df", "m1314_c1cb78793ce9", "m1361_0cb682fd4f49", "m1367_95b8ad0c8905", "m1385_9501e38c407a", "m1415_bc82b0eb93ab", "m1425_a4f981657932", "m1427_8dc1c85bd610", "m1434_4d9d035d8430", "m1436_fcfeea98abbb", "m1439_ba31d3cfa6e7", "m1477_99b3b43d36c6", "m831_ce32c2d56bad", "m841_b96717659456", "m1436_fcf8424f4aea", "m915_ad7948f816f3", "m1050_4d6eab25b6e3", "m1242_6d6e843d06b8", "m1411_a487e9f38e71", "m1446_4ae1908685ff", "m772_ccf86c271509", "m773_48ac12b1b7a7", "m774_6a97f3ee5f8e", "m775_77c4d9fd5966", "m1126_de738025cf83", "m1289_66c0bbf38e99", "m897_357d4f290e09", "m1007_8e1b61836519", "m1042_fc51c8f245af", "m1116_fe02b084f378", "m1130_2a41bf3155f9", "m1181_07836e62d8b0", "m1194_ea8ffeac017a", "m1265_9c22cec17d6f", "m1303_6bdf9a949289", "m1329_060a4c5fbd1a", "m1341_07d4dcaef26c", "m1470_afd5d391bdc0", "m890_0ea359570f18", "m891_6b82ebf7711d", "m919_cabdc052cbba", "m919_26e47ccd35bd", "m1282_afc0b5ef3d90", "m800_d23bf3dc8d7f", "m1012_e8f70e5ccca9", "m1064_88fcf11fb330", "m1136_100df1ff9cfe", "m1372_6e2c1f4929a4", "m1423_52a949b141f3", "m1481_c14ac58ba37b", "m1504_86f9ec27127a", "m1136_d5577762470c", "m1250_0d0b74eaba0e", "m790_6e4e73f6622c", "m843_818e8a62db36", "m848_c64d768e0b45", "m854_d9d552cbdda2", "m867_eb59e73a0dc8", "m883_cdbe2b0b9599", "m894_952e799e1140", "m940_80ff174d86c2", "m964_6bb561fac849", "m969_4854ed4fc99c", "m976_f018d11a2937", "m1006_f86997e1f5b5", "m1015_7e15fcce281a", "m1025_f6a861093657", "m1064_e7883014bd94", "m1091_186f0050761c", "m1143_e476135d2571", "m1144_a3ea8dae3656", "m1166_5fed866b53a0", "m1179_dc704b4bc227", "m1182_4d66cc4192f0", "m1186_412ec35cd287", "m1224_6301f37dc7e8", "m1266_2d1e88375364", "m1267_8bc57be9b3f3", "m1300_633bb833be99", "m1307_c9449291f140", "m1309_1e2c0ae2680b", "m1311_11191c705a1d", "m1317_e6379fe2f1a4", "m1331_6021776be03a", "m1338_a74d3b17bf99", "m1406_2343d25e36b5", "m844_7c4e4cca9e05", "m848_efc3dc54e13f", "m867_5a45102fc0a9", "m1179_31a44548d748", "m1266_bb62350e191e", "m1267_11246de98507", "m1317_280d4d32c0f8", "m1155_b01ba4d96fcb", "m1158_f6d72c765a18", "m1343_a42698607d64", "m1509_1f4a4a029353", "m818_b28e64b0b4f3", "m818_c21957d6cea9"]);
  let running248;
  function index248() {
    if (!running248) running248 = new Promise((resolve, reject) => {
      const script = document.createElement('script');
      script.src = '/v30/probes248.js';
      script.onload = () => window.probes248 ? resolve(window.probes248) : reject(Error());
      script.onerror = () => reject(Error());
      document.head.append(script);
    }).catch(e => {
      running248 = null;
      throw e;
    });
    return running248;
  }
  function bind248(root, key, m) {
    const wrap = root.querySelector('[data-probes248]');
    if (!wrap) return;
    const target = wrap.querySelector('[role=status]');
    let loaded = false;
    wrap.ontoggle = async () => {
      if (!wrap.open || loaded) return;
      loaded = true;
      target.textContent = 'Loading coverage…';
      try {
        const [labels, records] = await index248();
        if (!wrap.isConnected) return;
        const [n, linked, genes, source, evidence, rows] = records[key];
        if (n !== m.measured || linked + rows.reduce((sum, r) => sum + r[1], 0) !== n || !rows.every(([k, v]) => Object.hasOwn(labels, k) && Number.isSafeInteger(v) && v > 0)) throw Error();
        const native = evidence === 'Original assay targets';
        const title = native ? 'Original targets' : fmt(linked) + ' of ' + fmt(n) + ' rows linked to ' + fmt(genes) + ' distinct genes';
        const line = ([code, count]) => '<tr data-reason="' + esc(code) + '"><td>' + esc(labels[code]) + '</td><td style="text-align:right">' + fmt(count) + '</td></tr>';
        target.innerHTML = '<p><strong>' + title + '</strong></p>' + (rows.length ? '<table style="max-width:600px;width:100%;white-space:normal"><thead><tr><th>' + (native ? 'Source annotation' : 'Rows without a gene symbol') + '</th><th style="text-align:right">' + fmt(n - linked) + '</th></tr></thead><tbody>' + rows.map(line).join('') + '</tbody></table>' : '') + '<div class="bk-line">' + esc(source) + ' · ' + esc(evidence) + ' <a href="/v31/microarray_provenance.xlsx">Probe sources XLSX</a></div>';
        for (const el of target.querySelectorAll('td,th')) el.style.whiteSpace = el.cellIndex === 1 ? 'nowrap' : 'normal';
      } catch {
        loaded = false;
        target.textContent = 'Coverage could not be verified. Reopen to retry.';
      }
    };
  }
  const url = '/api/bk31',
    esc = x => String(x ?? '').replace(/[&<>"']/g, t => ({
      '&': '&amp;',
      '<': '&lt;',
      '>': '&gt;',
      '"': '&quot;',
      "'": '&#39;'
    })[t]),
    opt = (v, l = v) => '<option value="' + esc(v) + '">' + esc(l) + '</option>',
    opts = a => a.map(x => opt(x)).join(''),
    fmt = v => v == null ? '–' : typeof v === 'number' ? v === 0 ? '0' : Math.abs(v) < .001 ? v.toExponential(2) : Number.isInteger(v) ? v.toLocaleString('en-US') : String(+v.toPrecision(4)) : esc(v),
    get = async p => {
      const x = await fetch(url + '?' + new URLSearchParams(p));
      let o = await x.json().catch(() => ({}));
      if (!x.ok || o.error) throw Error(o.error || o.detail || 'Could not load results.');
      return o;
    },
    link = (p, s) => '<a href="' + url + '/download?' + esc(new URLSearchParams(p)) + '">' + esc(s) + '</a>',
    table = (cols, rows) => '<div class="bk-scroll"><table><thead><tr>' + cols.map(x => '<th>' + esc(x) + '</th>').join('') + '</tr></thead><tbody>' + rows.map(r => '<tr>' + r.map(x => '<td>' + fmt(x) + '</td>').join('') + '</tr>').join('') + '</tbody></table></div>',
    note = s => '<div class="bk-note">' + s + '</div>',
    err = e => '<div role="alert" class="bk-error">' + esc(e.message || e) + '</div>',
    pretty = s => String(s || '').replaceAll('_', ' '),
    text = (x, y, t, p = 'middle', extra = '') => '<text x="' + x + '" y="' + y + '" text-anchor="' + p + '" ' + extra + '>' + esc(t) + '</text>',
    line = (x, y, a, b, c = '#173045', w = 1) => '<line x1="' + x + '" y1="' + y + '" x2="' + a + '" y2="' + b + '" stroke="' + c + '" stroke-width="' + w + '"/>';
  const examples281 = {
    "m396_bf47455968ff": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m405_be3074ae8151": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m417_67f1423bca31": {
      "field": "Disease",
      "pair": ["CXCL8", "LYZ"]
    },
    "m421_9fed48aa4124": {
      "field": "Disease",
      "pair": ["CXCL8", "LYZ"]
    },
    "m438_56186f744fb9": {
      "field": "Subject status",
      "pair": ["LYZ", "STAT1"]
    },
    "m464_dc3bd246566a": {
      "field": "Study contrast br108",
      "pair": ["CXCL8", "LYZ"]
    },
    "m467_339ae4dbfc6a": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m467_a6427eff5beb": {
      "field": "",
      "pair": ["CXCL8", "STAT1"]
    },
    "m472_e20dca3a1477": {
      "field": "",
      "pair": ["S100A8", "LYZ"]
    },
    "m495_c293f6fbf309": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m534_89c4b0f9b407": {
      "field": "Study contrast br126",
      "pair": ["CXCL8", "LYZ"]
    },
    "m557_199aefbb9b4d": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m565_0de7bd1a0ff4": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m578_579e5ff34e77": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m580_d6969f664d65": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m589_0bd76a66f7a8": {
      "field": "Disease",
      "pair": ["CXCL8", "LYZ"]
    },
    "m595_5990021f3b25": {
      "field": "Disease",
      "pair": ["CXCL8", "LYZ"]
    },
    "m640_2e827588d818": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m645_761263611481": {
      "field": "Condition",
      "pair": ["CXCL8", "LYZ"]
    },
    "m665_555f53b5623d": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m696_6278ca414652": {
      "field": "Disease",
      "pair": ["CXCL8", "LYZ"]
    },
    "m697_de906f21c423": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m698_d2050f0c862d": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m698_da4e020aea8e": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m704_c6c412f5af1f": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m704_6b811a932a2e": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m709_488373544d69": {
      "field": "Health status",
      "pair": ["LYZ", "STAT1"]
    },
    "m711_046a186917d7": {
      "field": "",
      "pair": ["LYZ", "STAT1"]
    },
    "m715_df8b1ecfb5c4": {
      "field": "Disease",
      "pair": ["CXCL8", "LYZ"]
    },
    "m730_ee655386f8e8": {
      "field": "Study contrast ar1118",
      "pair": ["CXCL8", "LYZ"]
    },
    "m741_eb2d77c29352": {
      "field": "Disease",
      "pair": ["CXCL8", "LYZ"]
    },
    "m743_3af63a45333a": {
      "field": "",
      "pair": ["CXCL8", "LYZ"]
    },
    "m743_7ec51fc933ec": {
      "field": "Study contrast br63",
      "pair": ["CXCL8", "LYZ"]
    },
    "m1118_928d19f79b29": {
      "field": "Tissue",
      "pair": ["GAPDH", "MTTP"]
    },
    "m1217_f00255557152": {
      "field": "Study contrast ar923",
      "pair": ["LYZ", "STAT1"]
    },
    "m1295_52c827c5610b": {
      "field": "Condition",
      "pair": ["S100A8", "LYZ"]
    },
    "m1479_c7a42bdb509e": {
      "field": "",
      "pair": ["LYZ", "RAPGEF1"]
    }
  };
  function example281(box, p, z) {
    const candidate = examples281[p.key];
    if (!candidate || candidate.field !== p.field) return;
    const [x, y] = candidate.pair;
    const hasPair = z.by_arm?.some(arm => arm.p == null);
    const v = z.series[0].filter(Number.isFinite);
    if (z.series.length > 1 ? !hasPair : v.length >= 3 && new Set(v).size > 1) return;
    if ([x, y].every(g => [p.gene, p.gene2].includes(g))) return;
    const line = document.createElement('div'),
      a = document.createElement('a');
    line.className = 'bk-line';
    a.dataset.example281 = '';
    a.href = '/assay?' + new URLSearchParams({
      idx: p.idx,
      key: p.key,
      field: p.field,
      mode: 'expression',
      pair275: '1',
      gene: x,
      gene2: y
    });
    a.textContent = 'Try ' + x + ' + ' + y;
    a.title = 'Both profiles vary within each group and share at least three observations.';
    if (z.series.length === 1) line.append(document.createTextNode(!v.length ? 'No observed values' : v.length < 3 ? 'Fewer than 3 observations' : 'Constant profile'));
    line.append(a);
    box.querySelector('h4')?.after(line);
  }
  function evidence275(z, params, score) {
    const q = new URLSearchParams({
      idx: params.idx,
      key: params.key,
      mode: score ? 'score' : 'expression',
      field: params.field,
      gene2: params.gene2,
      pair275: '1'
    });
    if (score) q.set('signature', params.gene.slice(4));else q.set('gene', params.gene);
    const rows = z.by_arm.map(r => [pretty(r.arm), r.unit === 'donor' ? 'Donors' : 'Measurements', r.n + ' / ' + r.eligible_n, r.rho, r.p, r.holm ?? null, r.p == null ? r.reason281 || '–' : r.exact ? 'Exact' : '9,999 draws']);
    const flags = [];
    if (z.unassigned275) flags.push(fmt(z.unassigned275) + ' outside groups');
    const dropped = z.by_arm.reduce((sum, r) => sum + r.omitted.length, 0);
    if (dropped && !z.source389) flags.push(fmt(dropped) + ' without donor IDs omitted in linked groups');
    if (z.units274.some(s => s.columns.length > 1)) flags.push('Donor means within each group');
    const methods = '<details><summary>Test details</summary><p>Each point uses samples with both measurements. Repeated samples are averaged within donor and group. ' + (z.source389 ? 'Only verified donor IDs are included.' : 'Groups without donor IDs use individual measurements. If only some IDs are missing in a group, those samples are excluded.') + '</p><p>Two-sided Spearman permutation test by group. All orders are tested for 3–8 complete values, then 9,999 random orders with a fixed seed. Holm P covers the estimable groups shown. Constant values or fewer than three complete observations have no test.</p></details>';
    return '<div data-stats275>' + table(['Group', 'Unit', 'Complete / total', 'Spearman ρ', 'P', 'Holm P', 'Permutation'], rows) + (flags.length ? note(flags.map(esc).join(' · ')) : '') + '<div class="bk-line"><a data-link274 href="/assay?' + esc(q.toString()) + '">Link to plot</a>' + link({
      ...params,
      data274: 'ranks'
    }, 'Correlations TSV') + '</div>' + methods + '</div>';
  }
  function evidence274(z, params, score) {
    if (z.unassigned275 != null) return evidence275(z, params, score);
    if (!z.units274) return '';
    const out = [],
      q = new URLSearchParams({
        idx: params.idx,
        key: params.key,
        mode: score ? 'score' : 'expression',
        field: params.field
      });
    if (score) q.set('signature', params.gene.slice(4));else q.set('gene', params.gene);
    if (params.gene2) q.set('gene2', params.gene2);
    const sources = z.units274.reduce((sum, s) => sum + s.columns.length, 0);
    const n = new Set(z.units274.map(s => s.id)).size;
    const unit = z.paired274 ? 'paired donors' : z.units274[0].unit === 'donor' ? 'donors' : 'measurements';
    out.push('<div class="bk-line" data-count274><strong>' + fmt(n) + ' ' + unit + '</strong>' + (unit === 'measurements' ? '' : fmt(sources) + ' samples') + '<a data-link274 href="/assay?' + esc(q.toString()) + '">Link to plot</a></div>');
    if (z.by_arm) {
      const stats = z.by_arm.map(r => [pretty(r.arm), r.n, r.rho, r.p, r.holm ?? null, r.p == null ? r.reason281 || '–' : r.exact ? 'Exact' : '9,999 draws']);
      out.push('<div data-stats274>' + table(['Group', 'n', 'Spearman ρ', 'P', 'Holm P', 'Permutation'], stats) + link({
        ...params,
        data274: 'ranks'
      }, 'Correlations TSV') + '</div>');
    }
    return out.join('');
  }
  function chart(s, v, u, labels, field) {
    let rows = s.map((r, i) => [v[i], u[i], field ? r[field] || 'Unlinked' : 'All samples', r.id, i]).filter(r => r[0] != null && r[1] != null);
    if (!rows.length) return note('No complete observations.');
    let group = [...new Set(rows.map(r => r[2]))].sort();
    let x0 = 90,
      x1 = 680,
      y0 = 297,
      y1 = 20,
      svg = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 702 355" role="img" aria-label="' + esc(labels.join(' versus ')) + '">' + window.plotFrame61.svg(x0, y1, x1 - x0, y0 - y1);
    function scale(i, lo, hi, vert) {
      let vals = rows.map(r => r[i]),
        a = Math.min(...vals),
        b = Math.max(...vals),
        pad = (b - a || 1) * .08;
      a -= pad;
      b += pad;
      let sc = v => lo + (v - a) / (b - a) * (hi - lo);
      let base = (b - a) / 5,
        p = 10 ** Math.floor(Math.log10(base)),
        step = p * [1, 2, 2.5, 5, 10].find(k => k * p >= base);
      for (let j = Math.ceil(a / step); j <= Math.floor(b / step); j++) {
        let v = step * j,
          c = sc(v);
        svg += vert ? line(x0 - 4, c, x0, c) + text(x0 - 8, c + 4, fmt(v), 'end') : line(c, y0, c, y0 + 4) + text(c, y0 + 21, fmt(v));
      }
      return sc;
    }
    let y = scale(1, y0, y1, true),
      x = scale(0, x0, x1, false),
      clip = (s, n = 49) => s.length > n ? s.slice(0, n - 1) + '…' : s;
    svg += text(0, 0, clip(labels[1], 39), 'middle', 'transform="translate(18 160) rotate(-90)"') + text(385, 341, clip(labels[0]));
    let legend = '',
      colors = Box59.groupColors(s, field);
    group.forEach((g, j) => {
      let sub = rows.filter(r => r[2] === g),
        c = colors.get(g);
      for (let [a, b,, id] of sub) {
        let px = x(a),
          py = y(b);
        svg += '<circle cx="' + px + '" cy="' + py + '" r="' + (rows.length > 800 ? 2.6 : 4.2) + '" fill="' + c + '" stroke="#fff" stroke-width=".45" fill-opacity=".72"><title>' + esc([id, g, fmt(a), fmt(b)].join(' · ')) + '</title></circle>';
      }
      legend += '<span><i style="background:' + c + '"></i>' + esc(pretty(g)) + ' (' + sub.length + ')</span>';
    });
    return '<div class="bk-chart">' + svg + '</svg></div><div class="bk-legend">' + legend + '</div>';
  }

  // A comparison may use a project-level model or another matrix. Never infer its
  // sample group from the currently selected expression matrix.
  window.bkSource258 = (context, id) => {
    const source = context?.links?.[id],
      matrices = context?.matrices || [];
    const j = matrices.findIndex(r => r.key === source?.matrix),
      row = matrices[j];
    const platform = source?.platform || '';
    const suffix = platform && !row?.label?.includes(platform) ? ' · ' + platform : '';
    if (!row) return {
      label: 'Study level',
      note: 'Study-level result' + esc(suffix) + ' · No verified expression matrix',
      match: false
    };
    const match = row.key === context.matrix;
    const name = 'Matrix ' + (j + 1);
    const columns = source.evidence === 'profile_other_columns' ? ' · ' + source.samples + ' saved columns vs ' + row.n + ' matrix columns' : source.evidence === 'legacy_file' ? ' · Source file match' : '';
    const text = name + ' · ' + row.label.trim() + suffix + ' · ' + row.key + columns;
    const link = match ? '' : ' · <a href="/assay?' + esc(new URLSearchParams({
      idx: context.idx,
      key: row.key
    })) + '">Open source matrix</a>';
    return {
      label: name,
      match,
      note: (match ? '' : '<b>Other matrix</b> · ') + esc(text) + link
    };
  };
  window.bk31 = async function (root, par, t) {
    if (!root || !t?.idx) return;
    // The public microarray index is supplied with the selected matrix.
    function options387(parent, raw, choose) {
      const key = raw.trim().replace(/[！-～]/g, c => String.fromCharCode(c.charCodeAt(0) - 0xfee0)).replace(/　/g, ' ').replace(/[‐‑‒–−]/g, '-').toUpperCase();
      const {
        measured,
        native
      } = m.lookup387;
      if (!key || native.includes(key)) return false;
      const symbol = Object.hasOwn(terms387.alias, key) ? terms387.alias[key] : null;
      const candidates = Object.hasOwn(terms387.groups, key) ? terms387.groups[key] : null;
      if (!symbol && !candidates) return false;
      const line = document.createElement('div');
      line.className = 'bk-line';
      const text = document.createElement('strong');
      line.append(text);
      parent.append(line);
      if (symbol) {
        const missing = !measured.includes(symbol);
        text.textContent = raw.trim() + ' → ' + symbol + (missing ? ' · No mapped probe' : '');
        return missing;
      }
      if (Object.hasOwn(sharedChip390.terms, key)) {
        const genes = sharedChip390.terms[key];
        const present = genes.filter(g => measured.includes(g.toUpperCase()));
        text.textContent = raw.trim() + ' · ' + (present.length ? 'Choose a gene' : 'No mapped probe');
        const body = document.createElement('div');
        body.dataset.chip390 = '';
        body.style.cssText = 'flex:1 1 100%;max-width:44rem;min-width:0;overflow-wrap:anywhere';
        for (const name of genes) {
          const [description, id] = sharedChip390.labels[name];
          const row = document.createElement('div');
          row.style.cssText = 'display:flex;flex-wrap:wrap;gap:.35rem .8rem;align-items:center;padding:.35rem 0;border-bottom:1px solid #d4e4ed';
          const yes = present.includes(name);
          const pick = document.createElement(yes ? 'button' : 'span');
          pick.textContent = name;
          if (yes) {
            pick.type = 'button';
            pick.onclick = () => choose(name);
          }
          const proof = document.createElement('a');
          proof.textContent = description + ' ↗';
          proof.href = 'https://www.ncbi.nlm.nih.gov/gene/' + id;
          proof.title = 'NCBI Gene ' + id;
          proof.target = '_blank';
          proof.rel = 'noopener noreferrer';
          row.append(pick, proof);
          if (!yes) {
            const note = document.createElement('span');
            note.textContent = 'No mapped probe';
            note.style.marginLeft = 'auto';
            row.append(note);
          }
          body.append(row);
        }
        line.append(body);
        return true;
      }
      const available = candidates.filter(s => measured.includes(s));
      text.textContent = raw.trim() + (available.length ? ' · Choose a gene' : ' · No mapped probe');
      for (const target of available) {
        const b = document.createElement('button');
        const label = terms387.display[target] || target;
        b.type = 'button';
        b.textContent = label;
        b.onclick = () => choose(label);
        line.append(b);
      }
      return true;
    }
    let carry274 = null;
    let idx = String(t.idx),
      seq = 0,
      tab = 'pca',
      data,
      m,
      k,
      group = '',
      gene = par.get('gene') || '',
      second = '',
      set = '',
      de = '',
      a = '',
      b = '',
      custom = false,
      term = '',
      library = '',
      rank = '',
      featureView107 = 'gene_features';
    const $ = q => root.querySelector('[data-bk="' + q + '"]'),
      base = () => ({
        idx,
        key: k
      }),
      block = (id, s = '') => '<div data-bk="' + id + '">' + s + '</div>',
      sel = (id, label, html) => '<label style="min-width:0;max-width:100%">' + esc(label) + ' <select data-bk="' + id + '">' + html + '</select></label>',
      bind = (id, v, fn) => {
        let el = $(id);
        if (el) {
          if (v != null) el.value = v;
          el.onchange = () => fn(el.value);
        }
      },
      button = (id, label) => '<button type="button" data-bk="' + id + '">' + esc(label) + '</button>',
      choose = () => sel('group', 'Group by', opt('', 'All samples') + (['expression', 'score'].includes(tab) && m.strata274?.length ? '<optgroup label="Within groups">' + m.strata274.map(name => opt(name, pretty(name))).join('') + '</optgroup>' : '') + Object.entries(m.fields).map(([f, list]) => opt(f, m.gene_level && f === 'Study analysis' ? 'Study subset' : pretty(f))).join(''));
    // Selections live only in this open matrix. The stable one-based row IDs come
    // from its statistics endpoint, never from the order of a filtered table.
    let pick111 = null;
    // The matrix key gates both the navigation item and every probe index request.
    const catalog251 = {
      "m912_f7f288ce2c5d": {
        "platform": "GPL21572",
        "kinds": {
          "miRNA": 30424,
          "stem-loop": 3770,
          "snoRNA": 1491,
          "CDBox": 319,
          "HAcaBox": 155,
          "scaRna": 31,
          "Affymetrix Control Sequence": 27,
          "Spike-in controls": 22,
          "5.8s rRNA": 10
        },
        "scopes": {
          "control": 49,
          "human": 6609,
          "other": 29591
        },
        "total": 36249
      },
      "m871_27d59056381b": {
        "platform": "GPL22462",
        "kinds": {
          "MALR_Dfam": 40435,
          "HERV_Dfam": 37427,
          "HTA": 27789,
          "HERV_proto": 10041,
          "U133": 3259,
          "Opti": 1262,
          "Lines": 298,
          "lncRNA": 290,
          "virus": 13,
          "Centromeriques": 9
        },
        "scopes": {},
        "total": 120823
      },
      "m872_a7e729199ede": {
        "platform": "GPL22462",
        "kinds": {
          "MALR_Dfam": 58222,
          "HERV_Dfam": 53695,
          "HTA": 27378,
          "HERV_proto": 13548,
          "U133": 3130,
          "Opti": 1219,
          "Lines": 377,
          "lncRNA": 329,
          "Centromeriques": 16,
          "virus": 16
        },
        "scopes": {},
        "total": 157930
      }
    };
    const panels255 = {
      "m1110_fd713aadf992": {
        "platform": "GPL19978",
        "kinds": {},
        "scopes": {},
        "total": 3508,
        "fields": ["source", "target"],
        "examples": ["hsa_circRNA_000006", "ASCRP000002"]
      },
      "m1151_955e6f0a5519": {
        "platform": "GPL35323",
        "kinds": {},
        "scopes": {},
        "total": 72,
        "fields": ["source"],
        "examples": ["hsa-let-7a-5p", "hsa-miR-21-5p"]
      },
      "m1377_ceeb1eb80bc4": {
        "platform": "GPL20111",
        "kinds": {},
        "scopes": {},
        "total": 654,
        "fields": ["source"],
        "examples": ["hsa-let-7a", "hsa-miR-155", "hsa-miR-21"]
      },
      "m1464_c35812cef2af": {
        "platform": "GPL19162",
        "kinds": {
          "A": 338,
          "B": 258,
          "unlisted": 4
        },
        "scopes": {},
        "total": 600,
        "fields": ["source", "target", "taqman"],
        "examples": ["000377", "002307", "hsa-miR-155", "U6 rRNA"]
      }
    };
    Object.assign(catalog251, panels255);
    let state251 = null;
    const fields251 = {
      any: 'All identifiers',
      source: 'Probe ID',
      alias: 'Platform alias',
      accession: 'Accession',
      target: 'Target name',
      mirna: 'miRNA ID',
      family: 'Family',
      region: 'Region',
      spot: 'Spot ID',
      taqman: 'TaqMan assay ID'
    };
    function offer251(box, query) {
      const b = document.createElement('button');
      b.type = 'button';
      b.textContent = 'Look up “' + query + '” in platform records';
      b.onclick = () => {
        state251 = {
          key: k,
          term: query,
          scope: 'all',
          kind: '',
          field: 'any',
          offset: 0
        };
        tab = 'original251';
        paint();
      };
      box.appendChild(b);
    }
    function context251(box) {
      const state = state251;
      const row = state.origin;
      if (!row || row.source !== state.selected) return;
      const line = document.createElement('div'),
        back = document.createElement('button'),
        description = document.createElement('span');
      line.className = 'bk-line';
      back.type = 'button';
      back.dataset.bk = 'return251';
      back.textContent = 'Back to probe results';
      back.onclick = () => {
        tab = 'original251';
        paint();
      };
      description.textContent = [row.taqman ? 'TaqMan ' + row.taqman : '', row.build, row.alias ? 'Platform alias · ' + row.alias : '', row.kind, row.species, row.accession?.split(',')[0]].filter(Boolean).join(' · ');
      description.style.overflowWrap = 'anywhere';
      line.append(back, description);
      box.prepend(line);
    }
    function lookup251(body) {
      const card = catalog251[k],
        rna = card.platform === 'GPL21572';
      const extra = panels255[k],
        taq = card.platform === 'GPL19162',
        circ = card.platform === 'GPL19978';
      const names = {
        ...fields251,
        ...(taq ? {
          target: 'miRNA ID'
        } : circ ? {
          target: 'circRNA ID'
        } : extra ? {
          source: 'miRNA ID'
        } : {})
      };
      const options = extra ? ['any', ...extra.fields] : rna ? ['any', 'source', 'target', 'accession', 'mirna'] : ['any', 'source', 'target', 'alias', 'accession', 'family', 'region', 'spot'];
      const blank = () => ({
        key: k,
        term: '',
        field: 'any',
        scope: 'all',
        kind: '',
        offset: 0
      });
      if (!state251 || state251.key !== k) state251 = blank();
      const state = state251;
      const examples = extra ? extra.examples : rna ? ['MIMAT0000062', 'hsa-let-7a-5p', '20500112'] : ['CCL5', 'CARD16', 'NM_002985', 'LTR_2'];
      const countTitle = taq ? 'RT pre-amp pool' : rna ? 'RNA type' : 'Repertoire';
      const groupLabel = {
        human: 'Human, excluding controls',
        other: 'Other species',
        control: 'Controls'
      };
      const css = '<style>.bk31 .probe251{padding:10px 0;max-width:100%;min-width:0}.bk31 .probe251 label{display:flex;flex-direction:column;align-items:flex-start;gap:3px;min-width:0;max-width:100%;font-weight:600}.bk31 .probe251 select,.bk31 .probe251 input{font-weight:400;max-width:100%;width:100%;min-width:0}.bk31 .probe251 .bk-line{align-items:flex-end;gap:10px}.bk31 .probe251 label:first-child{flex:1 1 186px}.bk31 .probe251 .text251{background:transparent;border:0;color:#095b92;font-weight:500;text-decoration:underline;height:auto;padding:2px 4px}.bk31 .probe251 .record251{display:grid;grid-template-columns:minmax(160px,25%) minmax(0,1fr) auto;align-items:center;gap:8px 14px;padding:12px 8px;border-top:1px solid #cedfee;overflow-wrap:anywhere}.bk31 .probe251 .record251:nth-child(even){background:#f4f8fc}.bk31 .probe251 .record251 button{height:auto;white-space:normal}.bk31 .probe251 .record251 details{font-size:14px;margin-top:3px}.bk31 .probe251 .record251 summary{cursor:pointer;color:#095b92}.bk31 .probe251 .record251 span{display:block;font-size:14px}.bk31 .probe251 .record251 p{margin:3px 0}.bk31 [data-panel=original251]{font-weight:700}.bk31 .probe251 .tools251{display:flex;align-items:center;gap:6px 12px;flex-wrap:wrap;margin:12px 0}.bk31 .probe251 .chosen251{box-shadow:inset 4px 0 #125c97}@media(max-width:760px){.bk31 .probe251 .record251{grid-template-columns:minmax(0,1fr) auto}.bk31 .probe251 .record251 .detail251{grid-column:1/-1;grid-row:2}.bk31 .probe251 .record251 button{grid-column:2;grid-row:1}.bk31 .probe251 label{width:100%}}</style>';
      body.innerHTML = '<section class="probe251" aria-label="Probe lookup">' + css + '<div class="bk-line"><label>' + (extra && !taq && !circ ? 'Exact miRNA ID' : 'Exact identifier') + '<input type="search" maxlength="128" data-bk="query251"></label>' + (options.length > 2 ? sel('where251', 'Search by', options.map(v => opt(v, names[v])).join('')) : '') + (rna ? sel('scope251', 'Probe design', opt('all', 'All designs') + ['human', 'other', 'control'].map(x => opt(x, groupLabel[x] + ' (' + fmt(card.scopes[x]) + ')')).join('')) : '') + (Object.keys(card.kinds).length ? sel('kind251', countTitle, opt('', taq ? 'All pools' : rna ? 'All types' : 'All repertoires') + Object.entries(card.kinds).map(([v, n]) => opt(v, (v === 'unlisted' ? 'Unspecified' : v) + ' (' + fmt(n) + ')')).join('')) : '') + button('search251', 'Find probes') + button('clear251', 'Clear') + '</div>' + '<div>Examples ' + examples.map(v => '<button class="text251" type="button" data-example251="' + esc(v) + '">' + esc(v) + '</button>').join(' ') + '</div>' + '<div data-bk="rows251" aria-live="polite"></div></section>';
      const input = $('query251');
      function restore() {
        input.value = state.term;
        if ($('where251')) $('where251').value = state.field;
        if ($('kind251')) $('kind251').value = state.kind;
        if (rna) $('scope251').value = state.scope;
      }
      function more(fields) {
        const info = fields.filter(f => f[1]).map(([title, val]) => '<p>' + esc(title) + ' · ' + esc(val) + '</p>').join('');
        return info ? '<details><summary>Platform fields</summary>' + info + '</details>' : '';
      }
      function render(row) {
        const linked = row.matched.map(x => names[x]).join(', ');
        const name = rna ? row.target : row.target || row.alias || row.spot;
        const label = taq ? 'miRNA ID' : circ ? 'circRNA ID' : extra ? 'Target' : rna ? 'Target' : row.target ? 'Family or region' : row.alias ? 'Platform alias' : 'Spot ID';
        const facts = taq ? ['TaqMan ' + row.taqman, row.pool ? 'Pool ' + row.pool : 'Pool unspecified'] : circ ? [row.build] : extra ? [] : rna ? [row.kind, row.species, row.accession] : [row.kind, row.target && row.alias ? 'Alias · ' + row.alias : '', row.accession ? row.accession.split(',')[0] + (row.accession.includes(',') ? ' + more' : '') : ''];
        const extras = extra ? [] : rna ? [['Accession ID', row.accession_id], ['miRNA ID', row.mirna]] : [['Spot ID', row.spot], ['Platform alias', row.alias], ['GenBank accessions', row.accession], ['Family', row.family], ['Region', row.region]];
        return '<div class="record251' + (state.selected === row.source ? ' chosen251' : '') + '"><div><b>' + esc(row.source) + '</b><span>Row ' + fmt(row.pos) + '</span>' + (linked ? '<span>Matched · ' + esc(linked) + '</span>' : '') + '</div>' + (row.target === row.source && extra ? '<div class="detail251">miRNA ID</div>' : '<div class="detail251"><span>' + label + '</span><b>' + esc(name) + '</b><span>' + esc(facts.filter(Boolean).join(' · ')) + '</span>' + more(extras) + '</div>') + '<button type="button" data-plot251="' + esc(row.source) + '" aria-label="Plot probe ' + esc(row.source) + '">Plot</button></div>';
      }
      function readControls() {
        state.term = input.value.trim();
        state.field = $('where251')?.value || 'any';
        state.kind = $('kind251')?.value || '';
        state.scope = rna ? $('scope251').value : 'all';
        state.offset = 0;
        state.selected = '';
      }
      async function loadPage() {
        const ticket = ++seq,
          box = $('rows251');
        if (!state.term && state.field !== 'any') {
          box.textContent = 'Enter an identifier or choose All identifiers.';
          return;
        }
        box.textContent = 'Looking up platform records…';
        try {
          const {
            term,
            field,
            kind,
            scope,
            offset
          } = state;
          const data = await get({
            ...base(),
            view: 'original251',
            term,
            field,
            kind,
            scope,
            offset
          });
          if (ticket !== seq || state !== state251) return;
          const {
            rows,
            n,
            meta,
            limit
          } = data;
          if (meta.key !== k || meta.total !== m.measured || meta.platform !== card.platform) throw Error('Probe records do not match the selected matrix.');
          const title = n ? fmt(offset + 1) + '–' + fmt(offset + rows.length) + ' of ' + fmt(n) + (n === 1 ? ' probe' : ' probes') : 'No matching probes';
          box.innerHTML = '<div class="tools251"><b>' + title + '</b>' + (n > limit ? button('back251', 'Previous') + button('next251', 'Next') : '') + link({
            ...base(),
            view: 'original251',
            term,
            field,
            kind,
            scope
          }, 'Probe list XLSX') + '<a href="' + esc(meta.platform_url) + '" rel="noopener noreferrer" target="_blank">' + esc(meta.platform) + ' platform file</a><a href="' + esc(meta.study_url) + '" rel="noopener noreferrer" target="_blank">' + esc(meta.project) + '</a></div>' + (taq && !n && /^[0-9]{1,5}$/.test(term) ? '<div>TaqMan IDs use all six digits, including leading zeros.</div>' : '') + (rna || extra ? '' : '<div>Aliases describe the platform annotation. Each probe is plotted separately.</div>') + rows.map(render).join('');
          if (n > limit) {
            $('back251').disabled = !offset;
            $('next251').disabled = offset + rows.length >= n;
            $('back251').onclick = () => {
              state.offset = offset - limit;
              loadPage();
            };
            $('next251').onclick = () => {
              state.offset = offset + limit;
              loadPage();
            };
          }
          box.querySelectorAll('[data-plot251]').forEach(el => {
            el.onclick = () => {
              if (ticket !== seq || state !== state251) return;
              gene = state.selected = el.dataset.plot251;
              state.origin = rows.find(r => r.source === gene);
              second = '';
              tab = 'expression';
              paint();
              $('x')?.focus({
                preventScroll: true
              });
              $('body').scrollIntoView({
                block: 'nearest'
              });
            };
          });
        } catch (e) {
          if (ticket === seq) box.innerHTML = err(e);
        }
      }
      const search = () => {
        readControls();
        loadPage();
      };
      $('search251').onclick = search;
      input.onkeydown = e => {
        if (e.key === 'Enter') {
          e.preventDefault();
          search();
        }
      };
      $('clear251').onclick = () => {
        Object.assign(state, blank(), {
          selected: ''
        });
        restore();
        loadPage();
      };
      if ($('kind251')) $('kind251').onchange = search;
      if (rna) $('scope251').onchange = search;
      if ($('where251')) $('where251').onchange = () => {
        if (input.value.trim() || $('where251').value === 'any') search();else {
          ++seq;
          $('rows251').textContent = 'Enter an identifier.';
          input.focus();
        }
      };
      input.oninput = () => {
        ++seq;
        $('rows251').textContent = '';
      };
      body.querySelectorAll('[data-example251]').forEach(el => {
        el.onclick = () => {
          Object.assign(state, blank(), {
            term: el.dataset.example251,
            selected: ''
          });
          restore();
          loadPage();
        };
      });
      restore();
      loadPage();
    }
    function featurePicker111() {
      const state = pick111,
        picks = state.picks;
      const bar = $('select111');
      const go = $('compare111'),
        clear = $('clear111'),
        summary = $('picked111');
      function render() {
        const n = picks.size,
          unit = state.level === 'gene' ? 'gene' : 'probe';
        go.disabled = !n;
        go.textContent = n ? 'Compare ' + fmt(n) + ' ' + unit + (n === 1 ? '' : 's') : 'Compare selected';
        clear.hidden = !n;
        summary.replaceChildren();
        if (n) {
          const box = document.createElement(n > 5 ? 'details' : 'div');
          if (n > 5) {
            const title = document.createElement('summary');
            title.textContent = n === 250 ? 'Selected (250 limit)' : 'Selected (' + n + ')';
            box.append(title);
          }
          const line = document.createElement('div');
          line.className = 'bk-line';
          line.style.cssText = 'max-height:9rem;overflow:auto';
          for (const [id, name] of picks) {
            const x = document.createElement('button');
            x.type = 'button';
            x.textContent = name + ' ×';
            x.setAttribute('aria-label', 'Remove ' + name);
            x.style.cssText = 'max-width:100%;text-overflow:ellipsis;overflow:hidden;white-space:nowrap';
            x.onclick = () => {
              picks.delete(id);
              render();
            };
            line.append(x);
          }
          box.append(line);
          summary.append(box);
        }
        bar.parentElement.querySelectorAll('input[data-pick111]').forEach(input => {
          input.checked = picks.has(+input.dataset.pick111);
          input.disabled = !input.checked && n >= 250;
        });
      }
      clear.onclick = () => {
        picks.clear();
        state.local = true;
        render();
      };
      go.onclick = () => {
        if (picks.size) {
          state.local = true;
          state.request = true;
          tab = 'contrast';
          paint();
        }
      };
      function draw(z) {
        const table = $('table').querySelector('table');
        const header = document.createElement('th');
        header.textContent = 'Select';
        header.scope = 'col';
        table.tHead.rows[0].prepend(header);
        const mode = state.level;
        const nameColumn = z.columns.indexOf(mode === 'gene' ? 'Gene' : 'Source ID');
        const rowColumn = z.columns.indexOf(mode === 'gene' ? 'Gene row' : 'Probe row');
        const bound = mode === 'gene' ? m.mapped_genes : m.measured;
        table.querySelectorAll('tbody tr').forEach((tr, j) => {
          const td = document.createElement('td');
          tr.prepend(td);
          const record = z.rows[j],
            id = Number(record[rowColumn]),
            name = record[nameColumn];
          if (!Number.isSafeInteger(id) || id < 1 || id > bound || !name) return;
          const input = document.createElement('input');
          input.type = 'checkbox';
          input.dataset.pick111 = id;
          input.setAttribute('aria-label', 'Select ' + mode + ' ' + name);
          input.style.cssText = 'width:18px;height:18px;accent-color:#195985;vertical-align:middle;cursor:pointer;margin:2px';
          input.onchange = () => {
            if (state.level !== mode || pick111 !== state) return;
            state.local = true;
            if (input.checked && picks.size < 250) picks.set(id, name);else picks.delete(id);
            render();
          };
          td.append(input);
        });
        render();
      }
      render();
      return draw;
    }

    // Recorded rows and significance families stay unchanged by text and library filters.
    const updates267 = {
      "m493_ba6161158d08c0": {
        "updated": false,
        "url": null,
        "noP": false
      },
      "m803_aaf56f92ef82c0": {
        "updated": true,
        "url": "/assay?idx=803&key=m803_aaf56f92ef82&selected=m803_aaf56f92ef82&field=Subject+status&a=periodontitis+patient&b=healthy+individual&level=gene&mode=contrast",
        "noP": false
      },
      "m871_27d59056381bc0": {
        "updated": false,
        "url": null,
        "noP": false
      },
      "m873_6b1ff4768748c0": {
        "updated": true,
        "url": "/assay?idx=873&key=m873_6b1ff4768748&selected=m873_6b1ff4768748&field=Subject+status&a=Rheumatoid+arthritis&b=Healthy+control&level=gene&mode=contrast",
        "noP": false
      },
      "m905_1db8e8746c90c0": {
        "updated": true,
        "url": null,
        "noP": false
      },
      "m905_1db8e8746c90c1": {
        "updated": true,
        "url": null,
        "noP": false
      },
      "m912_f7f288ce2c5dc0": {
        "updated": false,
        "url": null,
        "noP": false
      },
      "m1067_7430a601079fc0": {
        "updated": true,
        "url": "/assay?idx=1067&key=m1067_7430a601079f&selected=m1067_7430a601079f&field=Disease&a=Rheumatoid+Arthritis+%28RA%29&b=Healthy+Control&level=gene&mode=contrast",
        "noP": false
      },
      "m1304_831ac7a06080c0": {
        "updated": true,
        "url": "/assay?idx=1304&key=m1304_831ac7a06080&selected=m1304_831ac7a06080&field=Disease&a=asthma&b=healthy&level=gene&mode=contrast",
        "noP": false
      },
      "m1345_b3883c8cb76dc0": {
        "updated": true,
        "url": "/assay?idx=1345&key=m1345_b3883c8cb76d&selected=m1345_b3883c8cb76d&field=Subject+status&a=Lupus+nephritis+patient&b=Healthy+control&level=gene&mode=contrast",
        "noP": false
      },
      "m1373_e2c73a6a1cc4c0": {
        "updated": true,
        "url": "/assay?idx=1373&key=m1373_e2c73a6a1cc4&selected=m1373_e2c73a6a1cc4&field=Disease&a=asthma&b=healthy&level=gene&mode=contrast",
        "noP": false
      },
      "m1444_245aca68def0c0": {
        "updated": true,
        "url": "/assay?idx=1444&key=m1444_245aca68def0&selected=m1444_245aca68def0&field=Sample+group&a=case&b=healthy_label&level=gene&mode=contrast",
        "noP": false
      },
      "legacy1449c6": {
        "updated": false,
        "url": null,
        "noP": true
      },
      "legacy1449c7": {
        "updated": false,
        "url": null,
        "noP": true
      }
    };
    for (const [id, url] of Object.entries({
      "m905_1db8e8746c90c0": "/assay?idx=905&key=m905_1db8e8746c90&selected=m905_1db8e8746c90&field=Subject+status+%C2%B7+PBMC&a=Allergic+Asthmatic&b=Healthy+Control&level=gene&mode=contrast",
      "m905_1db8e8746c90c1": "/assay?idx=905&key=m905_1db8e8746c90&selected=m905_1db8e8746c90&field=Subject+status+%C2%B7+whole+blood&a=Allergic+Asthmatic&b=Healthy+Control&level=gene&mode=contrast"
    })) updates267[id].url = url;
    const size267 = c => Number.isInteger(c.case) && c.case > 0 ? (Number.isInteger(c.ref) && c.ref > 0 ? fmt(c.case) + ' vs ' + fmt(c.ref) : 'Reported n = ' + fmt(c.case)) + ' (' + esc(c.unit) + ')' : 'Group sizes unavailable';
    const note267 = (c, path) => {
      const obj = updates267[c.key];
      if (!obj) return '';
      const text = obj.updated ? 'Gene labels were added after this comparison. The archive had no mapped background.' : obj.noP ? 'The deposited comparison contains fold changes without P values.' : 'No eligible gene sets were archived for this comparison.';
      if (!path && !obj.updated && !obj.noP) return '';
      const more = !obj.updated ? '' : obj.url ? ' <a data-current267 href="' + esc(obj.url) + '">Run current gene analysis</a> · Same samples, separate gene-level tests.' : ' The original groups are tissue-specific. Current preset groups combine tissues.';
      return '<div data-note267 style="line-height:1.5;overflow-wrap:anywhere;margin:.35rem 0">' + text + more + '</div>';
    };
    function recall267() {
      if (!location.hash.startsWith('#review267?')) return true;
      const parts = new URLSearchParams(location.hash.slice(11));
      const section = parts.get('section'),
        id = parts.get('de'),
        q = parts.get('term') || '',
        lib = parts.get('library') || '',
        method = parts.get('rank') || '';
      const ok = [...parts.keys()].every(key => ['section', 'de', 'term', 'library', 'rank'].includes(key) && parts.getAll(key).length === 1);
      const address = new URL(location.href);
      const loc = address.searchParams;
      if (!ok || !['de', 'pathways'].includes(section) || !root.querySelector('[data-panel="' + section + '"]') || !data.comparisons.some(c => c.key === id) || q.length > 256 || /[\r\n]/.test(q) || section === 'de' && (lib || method) || lib && !data.libraries.includes(lib) || !['', 'ora'].includes(method) || loc.getAll('idx').length !== 1 || loc.get('idx') !== idx || loc.getAll('key').length > 1 || (loc.get('key') || '') !== k) {
        $('body').innerHTML = err(Error('This comparison or filter is unavailable. Choose a study view above.'));
        return false;
      }
      de = id;
      tab = section;
      custom = false;
      term = q;
      library = lib;
      rank = method;
      return true;
    }
    function release267() {
      if (!location.hash.startsWith('#review267?')) return;
      const u = new URL(location.href);
      u.hash = '';
      history.replaceState(null, '', u);
    }
    function review267(p, z) {
      if (!['de', 'pathways'].includes(p.view) || p.de === 'custom' || p.term.trim().length > 256) return '';
      const params = {
        section: p.view,
        de: p.de,
        term: p.term.trim()
      };
      if (p.view === 'pathways') Object.assign(params, {
        rank: p.rank,
        library: p.library
      });
      if (location.hash.startsWith('#review267?')) {
        const address = new URL(location.href);
        address.hash = 'review267?' + new URLSearchParams(params);
        history.replaceState(null, '', address);
      }
      const url = '/api/bk31/download?' + new URLSearchParams({
        view: 'review267',
        idx: p.idx,
        key: p.key,
        ...params
      });
      const title = fmt(z.n) + ' of ' + fmt(z.total) + ' rows · all matches, source and filters';
      return ' <a data-review267 download href="' + esc(url) + '" title="' + esc(title) + '">' + (z.n ? 'Results ZIP' : 'Search record ZIP') + '</a>';
    }
    async function open(key) {
      state251 = null;
      carry274 = null;
      pick111 = null;
      rank = '';
      let ticket = ++seq;
      root.classList.add('bk31');
      root.textContent = 'Loading sample profiles…';
      try {
        const payload258 = await get({
          view: 'info',
          key,
          idx,
          resolve258: 1,
          ...(gene && par.get('pair275') !== '1' && !(par.get('mode') === 'expression' && par.get('field')?.includes(' · ')) && gene.length <= 80 && /^m\d+_/.test(key) ? {
            feature258: gene
          } : {})
        });
        if (ticket !== seq) return;
        data = payload258;
        m = data.meta;
        k = m.key;
        featureView107 = 'gene_features';
        group = Object.keys(m.fields).find(f => m.fields[f].length > 1 && m.fields[f].length <= 11) || '';
        const before258 = root.study258,
          route = data.result258;
        const approved = route && route.saved.length === t.tables.length && route.saved.every(id => t.tables.includes(id));
        root.study258 = {
          idx,
          matrix: k || '',
          matrices: data.matrices,
          links: approved ? route.links : {},
          focus: approved ? route.focus : ''
        };
        const labelled = id => window.bkSource258(root.study258, id);
        const match258 = data.comparisons.find(c => labelled(c.key).match);
        de = data.comparisons.find(c => c.key === key)?.key || match258?.key || data.comparisons[0]?.key || '';
        if (key && key !== k && !labelled(key).match) gene = '';
        if (before258) {
          const address = new URL(location.href);
          address.searchParams.set('idx', idx);
          address.searchParams.set('key', k);
          for (const name of ['gene', 'gene2', 'field', 'de']) address.searchParams.delete(name);
          address.hash = '';
          history.replaceState(null, '', address);
          root.dispatchEvent(new CustomEvent('matrix258'));
        }
        if (!data.matrices.length) {
          k = '';
          tab = 'de';
          custom = false;
          root.innerHTML = '<div class="bk-head"><h3>Deposited comparisons</h3>' + note('The source reports group differences without individual sample columns.') + '</div><div class="bk-nav"><button data-panel="de">Differential expression</button>' + (data.comparisons.some(c => c.enrichment) ? '<button data-panel="pathways">Enrichment</button>' : '') + '</div>' + block('body');
          root.querySelectorAll('[data-panel]').forEach(btn => {
            btn.onclick = () => {
              release267();
              tab = btn.dataset.panel;
              term = '';
              paint();
            };
          });
          if (recall267()) paint();
          return;
        }
        custom = !de;
        tab = m.pcs.length >= 2 ? 'pca' : 'expression';
        set = '';
        term = '';
        library = '';
        if (par.get('mode') === 'contrast' && m.n >= 6 && !m.units.includes('QC only')) tab = 'contrast';
        if (par.get('mode') === 'expression') tab = 'expression';
        if (par.has('field') && Object.hasOwn(m.fields, par.get('field'))) group = par.get('field');
        if (!before258 && par.get('pair275') === '1' && par.get('key') === k && (!par.has('field') || par.get('field') && !Object.hasOwn(m.fields, par.get('field')) || !par.get('gene2')?.trim())) throw Error('Check the linked group and second profile.');
        if (!before258 && (m.strata274?.includes(par.get('field')) || par.get('pair275') === '1' && par.get('key') === k)) {
          if (par.get('mode') === 'score') {
            const id = par.get('signature');
            if (!/^(0|[1-9][0-9]*)$/.test(id || '') || +id >= m.scores.length) throw Error('Select an available signature.');
            tab = 'score';
            set = id;
          }
          if (['expression', 'score'].includes(tab)) {
            group = par.get('field');
            if (m.strata274?.includes(group)) carry274 = {
              field: group
            };
            second = par.get('gene2') || '';
            if (gene.length > 128 || second.length > 128) throw Error('Check the requested feature names.');
          }
        }
        const probes = m.gene_level && !m.model_matrix,
          primary = m.target_kind ? [['matrix', 'Expression TSV'], ['targets', 'Target mapping TSV']] : probes ? [['genes', 'Gene matrix TSV'], ['annotation', 'Probe mapping TSV'], ['matrix', 'Probe matrix TSV']] : [['matrix', 'Expression TSV']];
        if (probes && m.n >= 6 && !m.units.includes('QC only')) pick111 = {
          key: k,
          picks: new Map(),
          level: 'gene',
          term: '',
          offset: 0
        };
        if (!gene) gene = m.example[0] || m.variable[0];
        root.innerHTML = '<div class="bk-head brief68"><h3>Sample expression</h3><div class="bk-line matrix68">' + sel('matrix', 'Matrix', data.matrices.map((r, j) => opt(r.key, j + 1 + '. ' + r.label + ' · ' + fmt(r.measured) + ' × ' + fmt(r.n))).join('')) + '</div>' + '<div><b>' + fmt(m.measured) + '</b> ' + (m.target_kind ? esc(m.target_kind) + ' probes (' + fmt(m.targets_named) + ' named)' : m.model_matrix ? 'genes' : (probes ? 'probes (' + fmt(m.mapped) + ' mapped)' : 'features') + ' &nbsp; · &nbsp; <b>' + fmt(m.mapped_genes) + '</b> mapped genes') + ' &nbsp; · &nbsp; ' + esc(m.mapping_method || m.platform) + ' &nbsp; · &nbsp; ' + esc(m.units) + '</div>' + (m.array_note ? note(esc(m.array_note)) : '') + (keys248.has(k) ? '<details data-probes248 style="grid-column:1/-1;min-width:0;justify-self:stretch"><summary style="cursor:pointer;font-weight:600;color:#145082;line-height:1.65">Probe coverage</summary><div role="status"></div></details>' : '') + '<details class="matrixFiles68"><summary>Downloads</summary><div class="bk-line">' + [...primary, ...(m.transformed ? [['source', 'Original scale']] : []), ['samples', 'Sample codes & PCs'], ...(probes ? [['gene_features', 'Gene statistics TSV'], ['probe_features', 'Probe statistics TSV']] : [['features', 'Feature statistics']]), ...(m.pcs.length ? [['loadings', 'PC loadings']] : []), ...(m.scores.length ? [['scores', 'All set scores']] : [])].map(([view, l]) => link({
          ...base(),
          view
        }, l)).join('') + '</div></details></div>' + '<div class="bk-nav">' + [...(m.pcs.length >= 2 ? [['pca', 'PCA & QC']] : []), ['expression', 'Expression & correlation'], ...(catalog251[k] ? [['original251', 'Probe lookup']] : []), ...(m.scores.length ? [['score', 'Program scores']] : []), ['features', 'Features'], ...(m.n >= 6 && !m.units.includes('QC only') ? [['contrast', 'Compare groups']] : []), ...(de ? [['de', 'Study comparisons'], ['pathways', 'Study enrichment']] : [])].map(([v, l]) => '<button type="button" data-panel="' + v + '">' + l + '</button>').join('') + '</div>' + block('body');
        bind248(root, k, m);
        if (catalog251[k]) root.querySelector('[data-panel=original251]').style.fontWeight = '700';
        if (m.units.includes('QC only')) root.querySelector('h3').textContent = 'Array quality control';
        bind('matrix', k, key => {
          gene = '';
          second = '';
          const saved = document.querySelector('#saved47 .origin258')?.closest('#saved47');
          if (saved) {
            saved.hidden = true;
            saved.inert = true;
            saved.querySelector('.origin258').replaceChildren();
          }
          open(key).then(() => {
            if (saved && k === key && root.isConnected && root.querySelector('[data-bk=matrix]')) {
              saved.hidden = false;
              saved.inert = false;
            }
          });
        });
        root.querySelectorAll('[data-panel]').forEach(btn => {
          btn.onclick = () => {
            release267();
            tab = btn.dataset.panel;
            term = '';
            paint();
          };
        });
        if (recall267()) paint();
      } catch (e) {
        if (ticket === seq) root.innerHTML = err(e);
      }
    }
    function paint() {
      const form = root.querySelector('.m44form');
      if (form && m.strata274) {
        const f = form.elements.field.value;
        if (m.strata274.includes(f) || Object.hasOwn(m.fields, f)) {
          if (m.strata274.includes(f) || m.strata274.includes(group)) group = f;
          carry274 = {
            field: f,
            a: form.elements.a?.value,
            b: form.elements.b?.value
          };
        } else carry274 = null;
      }
      if (form && pick111) {
        const field = form.elements.field.value;
        pick111.groups = {
          field,
          a: form.elements.a?.value,
          b: form.elements.b?.value,
          custom: ['a', 'b'].map(arm => [...form.querySelectorAll('[data-arm="' + arm + '"] [data-col]:checked')].map(input => +input.dataset.col))
        };
      }
      if (pick111 && tab === 'features') {
        if (!pick111.local && !pick111.picks.size) {
          pick111.term = term;
          pick111.offset = 0;
        }
        term = pick111.term;
        featureView107 = pick111.level === 'gene' ? 'gene_features' : 'probe_features';
      }
      ++seq;
      root.querySelectorAll('[data-panel]').forEach(el => el.setAttribute('aria-selected', el.dataset.panel === tab));
      let s = m.samples,
        body = $('body');
      if (tab === 'contrast') {
        window.matrix44(body, base(), s.map((v, i) => ({
          n: i + 1,
          label: v.id,
          measured: v.observed
        })), new Set(pick111?.picks.keys()), pick111, carry274);
        return;
      }
      if (tab === 'original251' && catalog251[k]) {
        lookup251(body);
        return;
      }
      if (tab === 'pca') {
        if (m.strata274?.includes(group)) group = '';
        let ops = m.pcs.map((q, i) => opt(i, 'PC' + (i + 1) + ' (' + q.toFixed(1) + '%)')).join('');
        body.innerHTML = '<div class="bk-line">' + choose() + sel('p1', 'X', ops) + sel('p2', 'Y', ops) + '</div><div class="bk-plots">' + block('pc') + block('sample') + '</div>' + note('PCA uses ' + fmt(m.pca_features) + ' high-variance features, centered and scaled across ' + fmt(m.pca_columns) + ' columns with missing values set to the feature mean. Column counts may include repeated samples. Matrix and model views can overlap.');
        function pca() {
          let l = +$('p1').value,
            r = +$('p2').value,
            labs = [l, r].map(j => 'PC' + (j + 1) + ' (' + m.pcs[j].toFixed(1) + '%)');
          $('pc').innerHTML = l === r ? note('Choose two different components.') : chart(s, s.map(v => v.pc?.[l]), s.map(v => v.pc?.[r]), labs, group);
          $('sample').innerHTML = table(['Column', pretty(group) || 'Donor', 'Measured', 'PC' + (l + 1), 'PC' + (r + 1)], s.map(v => [v.id, v[group || 'donor'], v.observed, v.pc?.[l], v.pc?.[r]]));
        }
        bind('p1', 0, pca);
        bind('p2', 1, pca);
        bind('group', group, v => {
          group = v;
          pca();
        });
        pca();
        return;
      }
      if (tab === 'expression' || tab === 'score') {
        let score = tab === 'score';
        body.innerHTML = '<div class="bk-line">' + choose() + (score ? sel('set', 'Signature', m.scores.map((v, j) => opt(j, v.library + ' · ' + v.name)).join('')) : '<label>' + (m.target_kind ? m.target_kind === 'HERV' ? 'Probe ID' : 'Target or probe ID' : m.model_matrix ? 'Gene' : m.gene_level ? 'Gene or probe ID' : 'Gene or feature') + ' <input data-bk="x" value="' + esc(gene) + '" maxlength="128"></label>') + '<label>Second ' + (m.target_kind ? 'target' : 'gene') + ' <input data-bk="y" placeholder="Optional" value="' + esc(second) + '" maxlength="128"></label>' + button('plot', 'Plot') + '</div>' + note('Examples &nbsp; ' + m.example.map(x => '<a href="#" data-gene="' + esc(x) + '">' + esc(x) + '</a>').join(' &nbsp; ')) + block('draw');
        function paired392(params, label) {
          const count = {
            "m1031_7cc2ece29571": 3,
            "m1104_514ba8a5c9e2": 4,
            "m1203_16c8bfa5582f": 1,
            "m1321_bc425cec4a17": 3,
            "m1354_796a99d7d8ce": 18,
            "m1486_9d86a2d4e043": 18,
            "m1491_210ff90769ea": 9,
            "m1039_2156f5bc86cb": 6,
            "m1445_b341fddec8b9": 2,
            "m837_fd081e78d384": 12
          }[params.key];
          if (!count) return;
          const add = (p, tag, text, css) => {
            const el = document.createElement(tag);
            if (text != null) el.textContent = text;
            if (css) el.style.cssText = css;
            p.append(el);
            return el;
          };
          const fold = document.createElement('details');
          $('draw').prepend(fold);
          fold.dataset.paired392 = '';
          fold.style.cssText = 'line-height:1.55;overflow-wrap:anywhere;border-block:1px solid #b5cde1;padding:.6rem;margin:.6rem 0;background:#f4f9fd;scroll-margin-top:7rem';
          add(fold, 'summary', 'Within-donor comparisons · ' + label + ' (' + count + ')', 'font-weight:bold;color:#124f79;cursor:pointer');
          const opener = document.getElementById('open37');
          if (opener) {
            add(fold, 'style', '@media(max-width:690px){body:has([data-paired392][open]) #dock37{display:none!important}}');
          }
          const control = add(fold, 'div', null, 'margin-top:.5rem');
          const body = add(fold, 'div');
          body.setAttribute('aria-live', 'polite');
          const base = {
              idx: params.idx,
              key: params.key
            },
            url = (name, d) => '/api/pairarray392/' + name + '?' + new URLSearchParams({
              ...base,
              ...d
            });
          const fmt = v => Number.isFinite(v) ? String(+v.toPrecision(4)) : '—';
          const link = (node, text, url) => {
            const a = add(node, 'a', text);
            a.href = url;
            return a;
          };
          const hash = location.hash.match(/^#paired392\?code=([a-zA-Z0-9_]{1,80})(?:&open=(visits|baseline)(?:&series=([a-zA-Z0-9_-]{1,60})&cohort=(all|paired|complete))?)?$/);
          const reveal412 = node => requestAnimationFrame(() => {
            if (node.isConnected && node.open) node.scrollIntoView({
              block: 'start'
            });
          });
          const jump412 = (node, text, href) => {
            const a = link(node, text, href);
            a.target = '_blank';
            a.rel = 'noopener';
            a.dataset.view412 = '';
            return a;
          };
          let active,
            opts,
            select,
            done = false,
            initial = hash?.[1];
          function render(z) {
            body.replaceChildren();
            if (!z.gene) {
              add(body, 'p', 'Choose a measured gene symbol for paired comparisons.');
              return;
            }
            const vars = {
              code: z.code,
              gene: z.gene
            };
            const self = {
              ...base,
              mode: 'expression',
              field: params.field || '',
              gene: z.gene
            };
            const target = '/assay?' + new URLSearchParams(self) + '#paired392?code=' + z.code;
            const view412 = z.arm && initial === z.code && hash?.[2] && (!hash[3] || hash[2] === 'visits') ? hash[2] : '';
            const retain412 = p => {
              if (body.isConnected && location.hash.startsWith('#paired392?')) history.replaceState(history.state, '', p);
            };
            const nav = add(body, 'div', null, 'display:flex;gap:.4rem 1.2rem;flex-wrap:wrap;margin:.5em 0');
            if (location.hash.startsWith('#paired392?')) history.replaceState(history.state, '', target);
            link(nav, 'Link to ' + z.gene + ' ↗', target);
            link(nav, 'Donor pairs TSV ↓', url('pairs.tsv', vars)).download = '';
            link(nav, 'All genes TSV ↓', url('genes.tsv', {
              code: z.code
            })).download = '';
            if (z.saved_url) link(nav, 'Study model ↗', z.saved_url);
            const box = add(body, 'div', null, 'display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,320px),1fr));gap:1rem;background:white;border:1px solid #b5cde1;padding:.65rem');
            box.dataset.result392 = z.code;
            const report = add(box, 'div');
            add(report, 'strong', z.gene + ' · ' + z.first_label + ' − ' + z.second_label);
            if (z.arm) {
              const counts = add(report, 'div', z.population + ' · ' + z.n + ' complete pairs');
              counts.dataset.long396 = '';
              add(report, 'div', z.first_label + ' (n = ' + z.n_first + ') · ' + z.second_label + ' (n = ' + z.n_second + ')');
            } else add(report, 'div', z.population + ' · ' + z.n + '/' + z.paired + ' complete pairs');
            add(report, 'div', 'Mean difference ' + fmt(z.mean_difference) + (z.p == null ? '' : ' · 95% CI [' + fmt(z.lo) + ', ' + fmt(z.hi) + ']'));
            if (z.p == null) add(report, 'div', z.n < 3 ? 'Fewer than three complete pairs' : 'No estimable test');else add(report, 'strong', 'P ' + fmt(z.p) + ' · BH q ' + fmt(z.q));
            add(report, 'div', z.method + ' · BH across ' + z.tested.toLocaleString('en-US') + ' genes within this comparison');
            add(report, 'div', z.scale);
            const plot = add(box, 'div');
            add(plot, 'strong', z.higher + ' higher · ' + z.lower + ' lower · ' + z.equal + ' unchanged');
            const graph = add(plot, 'div', null, 'max-height:21rem;overflow:auto;border:1px solid #aac4db;background:white;padding:4px');
            const limit = Math.max(1e-16, ...z.pairs.map(r => Math.abs(r.difference)));
            for (const r of z.pairs) {
              const row = add(graph, 'div', null, 'display:grid;grid-template-columns:3.5em 1fr 6em;align-items:center;font-variant-numeric:tabular-nums');
              add(row, 'span', r.donor);
              const track = add(row, 'div', null, 'background:linear-gradient(to right,#f3f8fc calc(50% - .5px),#10395c calc(50% - .5px),#10395c calc(50% + .5px),#f3f8fc calc(50% + .5px));height:.95em;position:relative');
              const d = r.difference;
              if (r.complete) {
                const w = 50 * Math.abs(d) / limit;
                add(track, 'div', null, 'position:absolute;height:100%;left:' + (d < 0 ? 50 - w : 50) + '%;width:' + w + '%;background:' + (d < 0 ? '#2166ac' : '#bc4535'));
              }
              add(row, 'span', (d > 0 ? '+' : '') + fmt(d), 'text-align:right');
            }
            if (z.arm) {
              {
                const panel = add(body, 'details', null, 'border-top:1px solid #b5cde1;margin-top:.55rem;padding-top:.45rem');
                panel.dataset.serial407 = '';
                if (view412 === 'visits') panel.open = true;
                add(panel, 'summary', 'Donor trajectories and visit distributions', 'font-weight:700;color:#12527d;cursor:pointer');
                const content = add(panel, 'div');
                const url407 = (name, params = {}) => '/api/serial407/' + name + '?' + new URLSearchParams({
                  ...base,
                  ...vars,
                  ...params
                });
                let request407,
                  loaded407 = false,
                  observe407;
                function mount407(data) {
                  content.replaceChildren();
                  const line = 'display:flex;align-items:end;gap:.45rem .9rem;flex-wrap:wrap;margin:.5rem 0';
                  const controls = add(content, 'div', null, line);
                  const backlink412 = jump412(content, 'Link to this visit series ↗', target);
                  let share412 = false;
                  const control = (caption, kind) => {
                    const wrap = add(controls, 'label', null, 'display:grid;gap:.15rem;max-width:100%;min-width:0;font-weight:bold');
                    add(wrap, 'span', caption);
                    const el = add(wrap, 'select', null, 'min-width:0;max-width:100%;width:auto;margin:0;font-weight:400');
                    el.dataset.filter407 = kind;
                    return el;
                  };
                  const sequence = data.sequences.length > 1 ? control('Induction → maintenance', 'sequence') : null;
                  if (sequence) for (const s of data.sequences) sequence.add(new Option(s.label + ' (' + s.rows.length + ')', s.id));
                  const scope = control('Donors', 'scope');
                  const donor = control('Highlight', 'donor');
                  const file = link(controls, 'Visit records TSV ↓', '#');
                  file.setAttribute('download', '');
                  file.style.paddingBlock = '.5rem';
                  const head = add(content, 'div', null, 'margin:.35rem 0');
                  const grid = add(content, 'div', null, 'display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,310px),1fr));gap:.6rem .9rem;align-items:center;background:white;border:1px solid #b5cde1;padding:.55rem');
                  const graph = add(grid, 'div', null, 'min-width:0');
                  const side = add(grid, 'div', null, 'min-width:0;font-variant-numeric:tabular-nums');
                  const stats = add(side, 'div');
                  const highlight = add(side, 'div', null, 'margin-top:.5rem');
                  highlight.setAttribute('aria-live', 'polite');
                  function calculate411(data, seq, scope) {
                    const visits = seq.cohorts[scope].distribution;
                    const people = seq.rows.filter(v => scope === 'all' || v[scope]);
                    const intervals = visits.slice(1).map((_, i) => [i, i + 1]);
                    if (data.first > data.second + 1) intervals.push([data.second, data.first]);
                    return intervals.map(([a, b]) => {
                      const before = visits[a],
                        after = visits[b];
                      const current = a === data.second && b === data.first;
                      const records = people.map(person => {
                        const v = person.values[a],
                          w = person.values[b];
                        const difference = Number.isFinite(v) && Number.isFinite(w) ? w - v : null;
                        return {
                          person,
                          difference
                        };
                      });
                      const values = records.map(v => v.difference).filter(Number.isFinite).sort((x, y) => x - y);
                      function quantile(f) {
                        if (!values.length) return null;
                        const pos = (values.length - 1) * f,
                          i = Math.floor(pos),
                          lo = values[i];
                        return lo + (pos - i) * (values[Math.ceil(pos)] - lo);
                      }
                      const marginal = Number.isFinite(before.median) && Number.isFinite(after.median) ? after.median - before.median : null;
                      const pairs419 = records.filter(v => v.difference !== null);
                      const mid419 = i => {
                        if (!pairs419.length) return null;
                        const u = pairs419.map(v => v.person.values[i]).sort((x, y) => x - y);
                        return (u[u.length - 1 >> 1] + u[u.length >> 1]) / 2;
                      };
                      const l419 = mid419(a),
                        r419 = mid419(b);
                      const paired419 = l419 === null ? null : r419 - l419;
                      const order419 = paired419 === null ? null : paired419 - quantile(.5);
                      const coverage419 = paired419 === null || marginal === null ? null : marginal - paired419;
                      return {
                        a,
                        b,
                        current,
                        records,
                        before,
                        after,
                        n: values.length,
                        median: quantile(.5),
                        q1: quantile(.25),
                        q3: quantile(.75),
                        marginal,
                        l419,
                        r419,
                        paired419,
                        order419,
                        coverage419
                      };
                    });
                  }
                  function tsv411(data, seq, scope, intervals) {
                    const names = ['project', 'key', 'comparison', 'gene', 'tissue', 'scale', 'arm', 'maintenance', 'sequence', 'scope', 'earlier', 'later', 'current_interval', 'donor', 'current_pair', 'all_visits', 'earlier_sample', 'later_sample', 'earlier_value', 'later_value', 'interval_pair', 'later_minus_earlier', 'cohort_n', 'paired_n', 'paired_q1', 'paired_median', 'paired_q3', 'earlier_n', 'earlier_median', 'later_n', 'later_median', 'difference_of_visit_medians', 'source_url', 'source_sha256', 'paired_earlier_median', 'paired_later_median', 'difference_of_paired_visit_medians', 'summary_order_shift', 'coverage_shift'];
                    const field = v => {
                      if (v == null) return '';
                      if (typeof v !== 'string') return String(v);
                      const s = v.replace(/[\t\r\n]/g, ' ');
                      return /^[=+@-]/.test(s) ? "'" + s : s;
                    };
                    const lines = [names.join('\t')];
                    for (const step of intervals) {
                      const {
                        a,
                        b,
                        current,
                        records,
                        n,
                        before,
                        after,
                        median,
                        q1,
                        q3,
                        marginal
                      } = step;
                      for (const {
                        person: r,
                        difference
                      } of records) {
                        lines.push([data.project, data.key, data.code, data.gene, data.tissue, data.scale, data.arm, seq.maintenance, seq.label, scope, data.visit_codes[a], data.visit_codes[b], current, r.donor, r.paired, r.complete, r.samples[a], r.samples[b], r.values[a], r.values[b], difference != null, difference, records.length, n, q1, median, q3, before.n_measured, before.median, after.n_measured, after.median, marginal, data.source_url, data.source_sha256, step.l419, step.r419, step.paired419, step.order419, step.coverage419].map(field).join('\t'));
                      }
                    }
                    return lines.join('\n') + '\n';
                  }
                  const changes411 = add(content, 'div', null, 'margin:.4rem 0;background:white;border:1px solid #b5cde1;padding:.45rem .55rem');
                  changes411.dataset.changes411 = '';
                  const tools411 = add(changes411, 'div', null, 'display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:.35em .9em;margin-bottom:.25em');
                  add(tools411, 'strong', 'Change by interval');
                  const button411 = add(tools411, 'button', 'Changes TSV ↓', 'font-size:.9em;padding:.15em .45em');
                  button411.type = 'button';
                  const body411 = add(changes411, 'div', null, 'display:grid;align-items:stretch;grid-template-columns:minmax(0,1.25fr) minmax(0,.6fr) minmax(0,1fr) minmax(0,1fr);font-variant-numeric:tabular-nums;font-size:.92em');
                  body411.setAttribute('role', 'table');
                  body411.setAttribute('aria-label', 'Within-person changes and differences of observed visit medians');
                  add(changes411, 'div', 'Later − earlier. Paired Δ uses the same donors. Visit medians use everyone measured at each visit.', 'margin-top:.32em;font-size:.92em');
                  let intervals411;
                  const fold419 = add(content, 'details', null, 'padding:.4rem .5rem;border:1px solid #bdd3e5;background:white;margin:.3rem 0 .6rem');
                  fold419.dataset.medians419 = '';
                  add(fold419, 'summary', 'Compare medians on the same donors', 'color:#114d77;font-weight:700;cursor:pointer');
                  const area419 = add(fold419, 'div');
                  const active423 = new Set();
                  function show419() {
                    for (const req of active423) req.abort();
                    active423.clear();
                    area419.replaceChildren();
                    for (const v of intervals411) {
                      const block = add(area419, 'div', null, 'margin-top:.6rem;border-top:1px solid #d7e4ed;padding-top:.45rem');
                      block.dataset.stage419 = v.a + '-' + v.b;
                      add(block, 'strong', data.short[v.a] + ' → ' + data.short[v.b] + ' · ' + v.n + ' pairs');
                      if (!v.n) {
                        add(block, 'div', 'No paired observations.');
                        continue;
                      }
                      const fields422 = new URLSearchParams({
                        ...base,
                        code: z.code,
                        sequence: seq.id,
                        scope: scope.value,
                        interval: v.a + '-' + v.b
                      });
                      const download422 = link(block, 'All genes TSV ↓', '/api/intervals422/genes.tsv?' + fields422);
                      download422.dataset.export422 = '';
                      download422.style.cssText = 'display:inline-block;margin:0 .45rem .25rem;font-weight:600';
                      download422.title = 'Paired and visit medians for this interval and donor group';
                      const line = (label, num, key) => {
                        const r = add(block, 'div', null, 'display:flex;justify-content:space-between;flex-wrap:wrap;gap:0 .4rem;line-height:1.55');
                        add(r, 'span', label);
                        const value = add(r, 'strong', fmt(num), 'font-variant-numeric:tabular-nums');
                        value.dataset.value419 = key;
                      };
                      line('Median of individual changes', v.median, 'individual');
                      line('Visit medians · paired donors', v.paired419, 'paired');
                      line('Visit medians · all measured', v.marginal, 'measured');
                      const note = add(block, 'div', null, 'padding:.25rem 0;font-size:.94em');
                      const signed = n => (n > 0 ? '+' : '') + fmt(n);
                      add(note, 'span', 'Summary order ' + signed(v.order419) + ' · Measurement coverage ' + signed(v.coverage419));
                      {
                        const box = add(block, 'details', null, 'margin:.3em 0');
                        box.dataset.direction423 = '';
                        add(box, 'summary', 'Check directions across genes', 'cursor:pointer;color:#114d77;font-weight:600');
                        const body = add(box, 'div');
                        let ready = false,
                          pending;
                        const mount = rows => {
                          body.replaceChildren();
                          const controls = add(body, 'div', null, 'display:flex;flex-wrap:wrap;gap:.4em .7em;align-items:center;margin:.5rem 0');
                          const dimension = add(controls, 'select', null, 'max-width:100%;font-size:.97rem');
                          dimension.setAttribute('aria-label', 'Change one factor');
                          for (const [k, name] of [['order', 'Summary order'], ['coverage', 'Measurement coverage']]) dimension.add(new Option(name, k));
                          const label = add(controls, 'label', 'Minimum |Δ| in both ');
                          const cutoff = add(label, 'input', null, 'width:6rem;font-size:1rem');
                          cutoff.type = 'number';
                          cutoff.step = 'any';
                          cutoff.min = '0';
                          cutoff.value = '0';
                          const prompt424 = add(body, 'label', 'Gene list (optional)', 'display:block;font-size:.94em;margin:.45em 0');
                          const symbolsBox424 = add(prompt424, 'textarea', null, 'display:block;width:100%;box-sizing:border-box;font:inherit;min-height:2.4em;padding:.35em;margin:.2em 0;resize:vertical');
                          symbolsBox424.dataset.list424 = '';
                          symbolsBox424.rows = 1;
                          symbolsBox424.setAttribute("autocorrect", "off");
                          symbolsBox424.autocomplete = 'off';
                          symbolsBox424.spellcheck = false;
                          symbolsBox424.placeholder = 'IL1B, S100A8, CXCL9';
                          const info424 = add(body, 'div', null, 'font-size:.92em;overflow-wrap:anywhere');
                          info424.dataset.info424 = '';
                          const measured424 = new Set(rows.map(r => r[0].toUpperCase()));
                          function list424() {
                            if (!symbolsBox424.value.trim()) return null;
                            if (symbolsBox424.value.length > 500000) {
                              info424.textContent = "Gene list exceeds 500,000 characters.";
                              return new Set();
                            }
                            const tokens = symbolsBox424.value.trim().toUpperCase().split(/[\s,;，；]+/).filter(Boolean);
                            const unique = new Set(tokens),
                              wanted = new Set(),
                              missing = [];
                            for (const id of unique) if (measured424.has(id)) wanted.add(id);else missing.push(id);
                            const repeated = tokens.length - unique.size;
                            info424.textContent = wanted.size + ' of ' + unique.size + ' symbols matched' + (repeated ? ' · ' + repeated + ' duplicate entries' : '') + (missing.length ? ' · ' + missing.length + ' unmatched' : '');
                            return wanted;
                          }
                          const count = add(body, 'strong');
                          count.dataset.count423 = '';
                          count.setAttribute('role', 'status');
                          const methods = add(body, 'div');
                          const table = add(body, 'div', null, 'margin-top:.4em;overflow:auto');
                          const save = add(body, 'button', 'Opposite directions TSV ↓', 'margin:.3em 0');
                          save.type = 'button';
                          let subset = [],
                            header;
                          const redraw = () => {
                            const order = dimension.value === 'order';
                            const minimum = cutoff.valueAsNumber;
                            info424.textContent = '';
                            table.replaceChildren();
                            save.hidden = true;
                            subset = [];
                            methods.textContent = order ? 'A · Median individual change   B · Difference of paired medians' : 'A · Difference of paired medians   B · Difference of all measured medians';
                            if (!Number.isFinite(minimum) || minimum < 0) {
                              count.textContent = 'Enter a nonnegative minimum.';
                              return;
                            }
                            let n = 0;
                            const symbols424 = list424();
                            if (symbols424 && symbols424.size === 0) {
                              count.textContent = '';
                              return;
                            }
                            for (const r of rows) {
                              if (symbols424 && !symbols424.has(r[0].toUpperCase())) continue;
                              const a = order ? r[1] : r[2],
                                b = order ? r[2] : r[3];
                              if (Math.min(Math.abs(a), Math.abs(b)) < Math.max(1e-12, minimum)) continue;
                              n++;
                              if (a < 0 !== b < 0) subset.push([r[0], a, b]);
                            }
                            count.textContent = n ? subset.length.toLocaleString('en') + ' of ' + n.toLocaleString('en') + ' genes with opposite directions · ' + (100 * subset.length / n).toFixed(1) + '%' : 'No genes above the minimum in both summaries.';
                            if (symbols424) info424.textContent += ' · ' + n + ' retained';
                            if (!subset.length) return;
                            save.hidden = false;
                            subset.sort((a, b) => Math.min(Math.abs(b[1]), Math.abs(b[2])) - Math.min(Math.abs(a[1]), Math.abs(a[2])));
                            header = ['project', 'matrix', 'comparison', 'sequence', 'cohort', 'earlier', 'later', 'criterion', 'minimum_absolute_change', 'gene', order ? 'median_individual_change' : 'difference_of_paired_medians', order ? 'difference_of_paired_medians' : 'difference_of_measured_medians', 'paired_n', 'earlier_n', 'later_n', 'scale'];
                            const head = add(table, 'div', null, 'display:grid;grid-template-columns:minmax(0,1.25fr) 1fr 1fr;gap:.5em;font-variant-numeric:tabular-nums');
                            for (const h of ['Gene', 'A', 'B']) add(head, 'strong', h);
                            for (const [gene, a, b] of subset.slice(0, 10)) {
                              const url = new URL(backlink412.href);
                              url.searchParams.set('gene', gene);
                              const btn = link(head, gene + ' ↗', url.href);
                              btn.target = '_blank';
                              btn.rel = 'noopener';
                              btn.style.overflowWrap = 'anywhere';
                              add(head, 'span', fmt(a));
                              add(head, 'span', fmt(b));
                            }
                            add(table, 'div', 'Showing ' + Math.min(subset.length, 10) + ' by the smaller |Δ|. Zeros excluded.', 'font-size:.94em');
                          };
                          save.onclick = () => {
                            if (!subset.length || !box.isConnected) return;
                            const meta = [data.project, data.key, z.code, seq.id, scope.value, data.visit_codes[v.a], data.visit_codes[v.b], dimension.value, cutoff.valueAsNumber];
                            const text = [header, ...subset.map(item => [...meta, ...item, v.n, v.before.n_measured, v.after.n_measured, data.scale])].map(r => r.join('\t')).join('\n') + '\n';
                            const u = URL.createObjectURL(new Blob([text], {
                              type: 'text/tab-separated-values;charset=utf-8'
                            }));
                            const a = document.createElement('a');
                            a.href = u;
                            a.download = ['HiMOHub', data.key, z.code, seq.id, scope.value, v.a, v.b, dimension.value, 'opposite.tsv'].join('_');
                            a.click();
                            setTimeout(() => URL.revokeObjectURL(u), 20000);
                          };
                          symbolsBox424.oninput = cutoff.oninput = dimension.onchange = redraw;
                          redraw();
                        };
                        box.ontoggle = async () => {
                          if (!box.open) {
                            pending?.abort();
                            pending = null;
                            return;
                          }
                          if (pending || ready || !box.isConnected) return;
                          const req = pending = new AbortController();
                          active423.add(req);
                          body.textContent = 'Reading interval…';
                          try {
                            const res = await fetch(download422.href, {
                              signal: req.signal
                            });
                            if (!res.ok) throw Error();
                            const lines = (await res.text()).trimEnd().split('\n');
                            const header = lines.shift().split('\t');
                            if (header[10] !== 'gene' || header[15] !== 'difference_of_measured_medians' || !lines.length) throw Error();
                            const rows = lines.map(s => {
                              const t = s.split('\t');
                              const row = [t[10], +t[11], +t[14], +t[15]];
                              if (!/^[A-Za-z0-9_.-]+$/.test(row[0]) || !row.slice(1).every(Number.isFinite) || t[1] !== data.key || t[2] !== z.code || t[3] !== seq.id || t[4] !== scope.value || t[5] !== data.visit_codes[v.a] || t[6] !== data.visit_codes[v.b] || Number(t[9]) !== v.n) throw Error();
                              return row;
                            });
                            if (box.isConnected && req === pending && box.open) {
                              mount(rows);
                              ready = true;
                            }
                          } catch {
                            if (box.isConnected && req === pending) body.textContent = 'Reopen to retry this interval.';
                          } finally {
                            active423.delete(req);
                            if (pending === req) pending = null;
                          }
                        };
                      }
                    }
                    add(area419, 'div', 'Each change is later minus earlier. Compare rows 1 and 2 to hold donors fixed, then rows 2 and 3 to include unpaired measurements.', 'margin:.35rem 0 .15rem;font-size:.94em');
                  }
                  button411.onclick = () => {
                    const file = new Blob([tsv411(data, seq, scope.value, intervals411)], {
                      type: 'text/tab-separated-values;charset=utf-8'
                    });
                    const url = URL.createObjectURL(file),
                      a = document.createElement('a');
                    a.download = ['HiMOHub_changes', data.key, data.code, data.row, seq.id, scope.value].join('_') + '.tsv';
                    a.href = url;
                    a.click();
                    setTimeout(() => URL.revokeObjectURL(url), 30000);
                  };
                  const plot415 = add(content, 'div', null, 'background:white;border:1px solid #b5cde1;padding:.45rem .55rem;margin:.35em 0;font-size:.92em;font-variant-numeric:tabular-nums');
                  plot415.dataset.distribution415 = '';
                  plot415.setAttribute('role', 'group');
                  plot415.setAttribute('aria-label', 'Within-donor expression changes by interval');
                  function draw415(chosen) {
                    plot415.replaceChildren();
                    const all = scope.value === 'all' ? intervals411 : calculate411(data, seq, 'all');
                    const max = Math.max(0, ...all.flatMap(t => t.records.map(v => Math.abs(v.difference ?? 0))));
                    const unit = max ? 10 ** (Math.floor(Math.log10(max)) - 1) : 1;
                    const edge = max ? Math.ceil(max / unit) * unit : 1;
                    const left = value => 50 + 50 * value / edge + '%';
                    const layout = 'display:grid;grid-template-columns:minmax(85px,7.6em) minmax(0,1fr);gap:.5em;align-items:center';
                    const head = add(plot415, 'div', null, layout + ';padding:.15em 0');
                    add(head, 'strong', 'Donor Δ');
                    const ticks = add(head, 'div', null, 'display:flex;justify-content:space-between;margin-inline:10px;position:relative');
                    add(ticks, 'span', '−' + fmt(edge));
                    add(ticks, 'strong', '0', 'position:absolute;left:50%;transform:translateX(-50%)');
                    add(ticks, 'span', '+' + fmt(edge));
                    for (const step of intervals411) {
                      const {
                        a,
                        b,
                        n,
                        current,
                        records
                      } = step;
                      const band = add(plot415, 'div', null, layout + ';margin:.2em 0');
                      band.dataset.band415 = a + '-' + b;
                      const labels = add(band, 'div', null, 'line-height:1.35');
                      add(labels, current ? 'strong' : 'span', data.short[a] + ' → ' + data.short[b], 'white-space:nowrap');
                      add(labels, 'div', 'n = ' + n).dataset.n415 = '';
                      const frame = add(band, 'div', null, 'border:1px solid #62829b;padding:0 9px;background:#f9fcfe');
                      const strip = add(frame, 'div', null, 'position:relative;height:44px');
                      add(strip, 'div', null, 'position:absolute;inset-block:0;left:50%;border-left:1.5px dashed #142743').dataset.zero415 = '';
                      const points = records.filter(r => Number.isFinite(r.difference)).sort((x, y) => x.difference - y.difference);
                      points.forEach(({
                        person,
                        difference
                      }, i) => {
                        const id = person.donor,
                          selected = chosen?.donor === id;
                        const yy = points.length === 1 ? 22 : 8 + 28 * ((i * .61803398875 + .5) % 1);
                        const dot = add(strip, 'button', null, 'all:unset;box-sizing:border-box;position:absolute;display:grid;place-items:center;cursor:pointer;left:' + left(difference) + ';top:' + yy + 'px;width:13px;height:13px;transform:translate(-50%,-50%);z-index:' + (selected ? 2 : 1));
                        dot.setAttribute('type', 'button');
                        dot.tabIndex = -1;
                        dot.dataset.point415 = id;
                        dot.dataset.delta415 = difference;
                        dot.setAttribute('aria-pressed', String(selected));
                        dot.title = id + ' · ' + data.short[a] + ' → ' + data.short[b] + ' · Δ ' + fmt(difference);
                        dot.setAttribute('aria-label', dot.title);
                        const color = selected ? '#ae3d21' : '#156e83';
                        const sz = selected ? 10 : 7;
                        add(dot, 'span', null, 'display:block;pointer-events:none;box-sizing:border-box;width:' + sz + 'px;height:' + sz + 'px;border-radius:50%;border:1px solid white;background:' + color + ';opacity:' + (selected ? 1 : chosen ? .36 : .86));
                        dot.onclick = () => {
                          donor.value = selected ? '' : id;
                          choose407();
                        };
                      });
                    }
                  }
                  function update411(chosen) {
                    body411.replaceChildren();
                    draw415(chosen);
                    const row = () => {
                      const el = add(body411, 'div', null, 'display:contents');
                      el.setAttribute('role', 'row');
                      return el;
                    };
                    const cell = (parent, value, first = false, header = false, style = '') => {
                      const elem = add(parent, 'div', value, 'border-bottom:1px solid #d6e5f0;padding:.24em .16em;min-width:0;text-align:' + (first ? 'left' : 'right') + ';' + style);
                      elem.setAttribute('role', header ? 'columnheader' : first ? 'rowheader' : 'cell');
                      return elem;
                    };
                    const head = row();
                    ['Interval', 'Pairs', 'Median paired Δ', 'Δ of visit medians'].forEach((label, i) => cell(head, label, !i, true, 'font-weight:700'));
                    for (const step of intervals411) {
                      const {
                        a,
                        b,
                        n,
                        current,
                        median,
                        marginal,
                        records
                      } = step;
                      const r = row();
                      r.dataset.interval411 = a + '-' + b;
                      const name = cell(r, '', true, false, current ? 'font-weight:700' : '');
                      add(name, 'span', data.short[a] + ' → ', 'white-space:nowrap');
                      add(name, 'span', data.short[b], 'white-space:nowrap');
                      if (chosen) {
                        const individual = records.find(q => q.person.donor === chosen.donor);
                        const value = individual?.difference;
                        const text = add(name, 'div', chosen.donor + ' · ' + (value == null ? 'No pair' : fmt(value)), 'color:#9c321b;font-size:.96em');
                        text.dataset.individual411 = chosen.donor;
                      }
                      cell(r, String(n));
                      const target = cell(r, fmt(median), false, false, 'font-weight:700;color:#0f4c74');
                      target.dataset.paired411 = '';
                      if (n) target.title = 'Q1 ' + fmt(step.q1) + ' · Q3 ' + fmt(step.q3);
                      const value411 = cell(r, '');
                      add(value411, 'span', fmt(marginal)).dataset.marginal411 = '';
                      if (step.before.n_measured !== n || step.after.n_measured !== n) {
                        const text = 'n ' + step.before.n_measured + ' → ' + step.after.n_measured;
                        add(value411, 'div', text, 'font-size:.95em').dataset.sizes411 = '';
                      }
                    }
                  }
                  if (sequence) add(content, 'div', 'Each maintenance label is shown separately. The induction comparison spans ' + data.sequences.length + ' labels.');
                  let seq,
                    group,
                    rows,
                    width = -1;
                  function chart407(force) {
                    const w = Math.min(800, Math.max(244, Math.floor(graph.getBoundingClientRect().width)));
                    if (!force && w === width) return;
                    width = w;
                    const h = 239,
                      top = 13,
                      low = h - 42,
                      margin = 46;
                    const x = i => margin + (i + .5) * (w - margin - 8) / data.visits.length;
                    const measured = seq.rows.flatMap(s => s.values.filter(Number.isFinite));
                    const min = Math.min(...measured),
                      max = Math.max(...measured);
                    const pad = (max - min) * .06 || Math.max(.1, Math.abs(min) * .05);
                    const y = v => low - (v - min + pad) * (low - top) / (max - min + 2 * pad);
                    const node = (parent, tag, props, text) => {
                      const el = document.createElementNS('http://www.w3.org/2000/svg', tag);
                      for (const [name, value] of Object.entries(props)) el.setAttribute(name, value);
                      if (text != null) el.textContent = text;
                      parent.append(el);
                      return el;
                    };
                    const root = node(graph, 'svg', {
                      viewBox: '0 0 ' + w + ' ' + h,
                      width: '100%',
                      role: 'img',
                      'aria-label': data.gene + ' by visit in ' + seq.label,
                      'font-family': 'Arial, sans-serif',
                      'font-size': 12,
                      fill: '#0e213b',
                      style: 'display:block;width:100%;height:auto'
                    });
                    graph.replaceChildren(root);
                    const txt = (a, b, t, anchor = 'middle') => node(root, 'text', {
                      x: a,
                      y: b,
                      'text-anchor': anchor
                    }, t);
                    const seg = (a, b, c, d, color, thickness = 1) => node(root, 'line', {
                      x1: a,
                      y1: b,
                      x2: c,
                      y2: d,
                      stroke: color,
                      'stroke-width': thickness
                    });
                    for (let i = 0; i <= 4; i++) {
                      const v = min - pad + i * (max - min + 2 * pad) / 4;
                      seg(margin, y(v), w - 8, y(v), '#d8e3ee');
                      txt(margin - 6, y(v) + 4, String(+v.toPrecision(3)), 'end');
                    }
                    node(root, 'rect', {
                      x: margin,
                      y: top,
                      width: w - margin - 8,
                      height: low - top,
                      fill: 'none',
                      stroke: '#23374d'
                    });
                    const groupWidth = Math.min(34, (w - margin - 8) / data.visits.length * .5);
                    group.distribution.forEach((stat, i) => {
                      const xx = x(i);
                      const text = txt(xx, low + 16, data.short[i]);
                      if (i === data.first || i === data.second) text.setAttribute('font-weight', '700');
                      txt(xx, low + 33, 'n=' + stat.n_measured);
                      if (stat.n_measured) {
                        node(root, 'rect', {
                          x: xx - groupWidth / 2,
                          y: y(stat.q3),
                          width: groupWidth,
                          height: y(stat.q1) - y(stat.q3),
                          fill: '#d7eafa',
                          stroke: '#376887'
                        });
                      }
                    });
                    const selected = donor.value;
                    for (const s of rows) {
                      if (selected === s.donor) continue;
                      s.values.forEach((v, i) => {
                        if (i && Number.isFinite(v) && Number.isFinite(s.values[i - 1])) {
                          const path = seg(x(i - 1), y(s.values[i - 1]), x(i), y(v), '#327091', 1);
                          path.setAttribute('opacity', selected ? .08 : Math.min(.6, 2 / Math.sqrt(rows.length)));
                          path.setAttribute('data-segment407', s.donor + '-' + i);
                        }
                      });
                    }
                    group.distribution.forEach((stat, i) => {
                      if (stat.n_measured) seg(x(i) - groupWidth / 2, y(stat.median), x(i) + groupWidth / 2, y(stat.median), '#102847', 2.4);
                    });
                    for (const s of [...rows.filter(v => v.donor !== selected), ...rows.filter(v => v.donor === selected)]) {
                      const focus = s.donor === selected;
                      s.values.forEach((v, i) => {
                        if (!Number.isFinite(v)) return;
                        if (focus && i && Number.isFinite(s.values[i - 1])) {
                          const path = seg(x(i - 1), y(s.values[i - 1]), x(i), y(v), '#ae3d21', 2.5);
                          path.setAttribute('data-segment407', s.donor + '-' + i);
                        }
                        const dot = node(root, 'circle', {
                          cx: x(i),
                          cy: y(v),
                          r: focus ? 4.4 : 2.7,
                          fill: focus ? '#ae3d21' : '#156e83',
                          opacity: focus ? 1 : selected ? .25 : .75,
                          'data-donor407': s.donor,
                          'data-visit407': i,
                          style: 'cursor:pointer'
                        });
                        node(dot, 'title', {}, s.donor + ' · ' + data.visits[i] + ' · ' + fmt(v) + ' · ' + s.samples[i]);
                        dot.onclick = () => {
                          donor.value = focus ? '' : s.donor;
                          choose407();
                        };
                      });
                    }
                  }
                  function choose407() {
                    highlight.replaceChildren();
                    const chosen = rows.find(s => s.donor === donor.value);
                    if (chosen) {
                      add(highlight, 'strong', chosen.donor + ' · ' + data.gene, 'color:#9c321b');
                      chosen.values.forEach((v, i) => add(highlight, 'div', data.short[i] + ' · ' + (v == null ? 'No measurement' : chosen.samples[i] + ' · ' + fmt(v))));
                    } else add(highlight, 'div', 'Select a point or donor to see sample values.');
                    update411(chosen);
                    chart407(true);
                  }
                  function chooseCohort() {
                    group = seq.cohorts[scope.value];
                    intervals411 = calculate411(data, seq, scope.value);
                    show419();
                    rows = seq.rows.filter(s => scope.value === 'all' || s[scope.value]);
                    const keep = donor.value;
                    donor.replaceChildren(new Option('All donors', ''));
                    for (const t of rows) donor.add(new Option(t.donor, t.donor));
                    if (rows.some(s => s.donor === keep)) donor.value = keep;
                    file.href = url407('records.tsv', {
                      scope: scope.value,
                      sequence: seq.id
                    });
                    const href412 = target + '&open=visits&series=' + encodeURIComponent(seq.id) + '&cohort=' + scope.value;
                    backlink412.href = href412;
                    if (share412 && view412 === 'visits') retain412(href412);
                    head.replaceChildren();
                    add(head, 'strong', data.gene + ' · ' + seq.label);
                    add(head, 'span', ' · ' + data.scale);
                    stats.replaceChildren();
                    add(stats, 'div', 'Median [Q1, Q3]', 'font-weight:700;padding-bottom:.25rem');
                    const table = add(stats, 'div', null, 'display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1.15fr);gap:.25rem .45rem;font-size:.94em');
                    group.distribution.forEach((q, i) => {
                      add(table, 'div', data.visits[i]);
                      const text = q.n_measured ? fmt(q.median) + ' [' + fmt(q.q1) + ', ' + fmt(q.q3) + ']' : 'No measurement';
                      const cell = add(table, 'div', text);
                      cell.dataset.median407 = i;
                    });
                    add(stats, 'div', 'Lines connect adjacent measured visits only.', 'margin-top:.4rem');
                    const outside = rows.reduce((n, r) => n + r.outside_schedule, 0);
                    if (outside) add(stats, 'div', outside + ' early-termination ' + (outside === 1 ? 'record' : 'records') + ' outside the visit schedule.');
                    choose407();
                  }
                  function chooseSequence() {
                    seq = data.sequences.find(v => v.id === sequence?.value) || data.sequences[0];
                    const keep = scope.value;
                    scope.replaceChildren();
                    for (const [k, label] of [['all', 'All donors'], ['paired', 'Current pair'], ['complete', 'All visits measured']]) {
                      const n = seq.cohorts[k].n;
                      const option = new Option(label + ' (' + n + ')', k);
                      option.disabled = !n;
                      scope.add(option);
                    }
                    scope.value = seq.cohorts[keep]?.n ? keep : 'all';
                    chooseCohort();
                  }
                  if (sequence) sequence.onchange = chooseSequence;
                  scope.onchange = chooseCohort;
                  donor.onchange = choose407;
                  const series412 = view412 === 'visits' && hash[3];
                  const requested412 = series412 && data.sequences.find(s => s.id === series412);
                  if (series412 && !requested412?.cohorts?.[hash[4]]?.n) {
                    content.replaceChildren();
                    add(content, 'p', 'This series or donor group is unavailable for the selected visits.');
                    jump412(content, 'Open the comparison ↗', target);
                    retain412(target);
                    reveal412(panel);
                    return;
                  }
                  if (series412 && sequence) sequence.value = series412;
                  share412 = !series412;
                  chooseSequence();
                  if (series412) {
                    scope.value = hash[4];
                    share412 = true;
                    chooseCohort();
                  }
                  if (view412 === 'visits') reveal412(panel);
                  if (typeof ResizeObserver !== 'undefined') {
                    observe407 = new ResizeObserver(() => {
                      if (!panel.isConnected) observe407.disconnect();else if (panel.open) chart407(false);
                    });
                    observe407.observe(graph);
                  }
                }
                panel.ontoggle = async () => {
                  if (!panel.open) {
                    request407?.abort();
                    return;
                  }
                  if (loaded407) return;
                  const req = request407 = new AbortController();
                  const current = () => !req.signal.aborted && request407 === req && panel.open && panel.isConnected;
                  content.textContent = 'Loading visits…';
                  try {
                    const response = await fetch(url407('visits.json'), {
                      signal: req.signal
                    });
                    if (!response.ok) throw Error();
                    const data = await response.json();
                    if (data.key !== base.key || data.gene !== z.gene || data.code !== z.code || data.paired !== z.n || data.n !== z.donors) throw Error();
                    if (current()) {
                      mount407(data);
                      loaded407 = true;
                    }
                  } catch {
                    if (current()) content.textContent = 'Visit records unavailable. Reopen to retry.';
                  }
                };
              }
              const sub = add(body, 'details', null, 'border-block:1px solid #b5cde1;margin:.55rem 0;padding:.45rem 0');
              sub.dataset.repeat399 = '';
              if (view412 === 'baseline') sub.open = true;
              add(sub, 'summary', 'Complete follow-up and donor overlap', 'font-weight:700;color:#12527d;cursor:pointer');
              const area = add(sub, 'div');
              area.setAttribute('aria-live', 'polite');
              const path = name => '/api/fixed399/' + name + '?' + new URLSearchParams({
                ...base,
                code: z.code,
                ...(name === 'pairs.tsv' || name === 'pair.json' ? {
                  gene: z.gene
                } : {})
              });
              let pending,
                shown = false;
              function show(t) {
                area.replaceChildren();
                add(area, 'strong', t.gene + ' · ' + t.population);
                add(area, 'div', 'Required visits · ' + t.visits.join(' → '));
                const nav = add(area, 'div', null, 'display:flex;flex-wrap:wrap;gap:.5rem 1rem;margin:.35em 0');
                for (const [k, label] of [['pairs', 'Retention'], ['genes', 'All genes'], ['overlap', 'Overlap']]) link(nav, label + ' TSV ↓', path(k + '.tsv')).download = '';
                if (t.same_set) add(area, 'div', 'All ' + t.main_n + ' pairs have complete follow-up. The original estimates apply.');else {
                  const group = add(area, 'div', null, 'display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,18em),1fr));gap:.6em');
                  for (const [key, title] of [['main', 'Visit pair'], ['fixed', 'Complete follow-up']]) {
                    const v = t[key],
                      box = add(group, 'div', null, 'border:1px solid #b5cde1;background:white;padding:.6rem');
                    box.dataset.set399 = key;
                    add(box, 'strong', title + ' · ' + v.n + ' donors');
                    add(box, 'div', 'Mean difference ' + fmt(v.effect) + ' · 95% CI [' + fmt(v.lo) + ', ' + fmt(v.hi) + ']');
                    add(box, 'b', 'P ' + fmt(v.p) + ' · BH q ' + fmt(v.q));
                    add(box, 'div', v.method + ' · ' + v.tested.toLocaleString('en-US') + ' genes');
                  }
                  add(area, 'div', 'Change in estimate ' + fmt(t.effect_shift) + ' · ' + t.excluded_n + ' excluded · mean difference among excluded donors ' + fmt(t.excluded_mean));
                  if (t.direction === 'reversed') add(area, 'strong', 'The estimates have opposite signs. These samples overlap.');
                  add(area, 'div', 'Each fit adjusts across genes separately. Restricting to complete follow-up changes who is included.');
                  const hidden = add(area, 'details');
                  add(hidden, 'summary', 'Missing visits (' + t.excluded_n + ')');
                  for (const p of t.pairs) if (!p.retained) add(hidden, 'div', p.donor + ' · ' + p.missing_visits.join(', '));
                }
                if (!t.same_set) {
                  const sub401 = add(area, 'details', null, 'margin:.6em 0;padding:.55em;border:1px solid #b5cde1;background:white');
                  sub401.dataset.baseline401 = '';
                  if (view412 === 'baseline') sub401.open = true;
                  add(sub401, 'summary', 'Initial expression by follow-up completeness', 'cursor:pointer;font-weight:700;color:#12527d');
                  const result401 = add(sub401, 'div');
                  result401.setAttribute('aria-live', 'polite');
                  const url401 = name => path(name).replace('/fixed399/', '/retention401/');
                  const draw401 = d => {
                    result401.replaceChildren();
                    jump412(result401, 'Link to this baseline comparison ↗', target + '&open=baseline');
                    if (view412 === 'baseline') {
                      retain412(target + '&open=baseline');
                      reveal412(sub401);
                    }
                    const head = add(result401, 'div', null, 'margin:.55em 0;display:flex;flex-wrap:wrap;gap:.2em .8em');
                    add(head, 'strong', d.gene + ' · ' + d.baseline_label);
                    add(head, 'span', d.scale);
                    add(result401, 'div', 'All scheduled visits · ' + d.complete_n + ' donors · mean ' + fmt(d.complete_mean));
                    if (d.incomplete_observed) {
                      add(result401, 'div', 'Missing other visits · ' + d.incomplete_observed + ' donors · mean ' + fmt(d.incomplete_mean));
                      add(result401, 'strong', 'Complete − incomplete  ' + fmt(d.effect));
                      if (d.status === 'tested') {
                        add(result401, 'span', ' · 95% CI [' + fmt(d.lo) + ', ' + fmt(d.hi) + ']');
                        add(result401, 'div', 'Welch test · P ' + fmt(d.p) + ' · BH q ' + fmt(d.q) + ' across ' + d.tested.toLocaleString('en-US') + ' genes');
                        const rankBox = add(result401, 'div', null, 'margin:.5em 0;border-left:3px solid #11677c;padding:.45em .7em;background:#f1f7fa');
                        rankBox.dataset.rank405 = '';
                        const rankURL = name => url401(name).replace('/retention401/', '/rank405/');
                        const rank405 = async () => {
                          rankBox.textContent = 'Checking ranks…';
                          const current = () => rankBox.isConnected && result401.contains(rankBox);
                          try {
                            const r = await fetch(rankURL('pair.json'));
                            if (!r.ok) throw Error();
                            const v = await r.json();
                            if (!current()) return;
                            if (v.status !== 'tested' || v.gene !== d.gene || v.code !== d.code || v.n_complete !== d.complete_n || v.n_incomplete !== d.incomplete_observed || v.welch_q !== d.q || v.welch_p !== d.p) throw Error();
                            rankBox.replaceChildren();
                            add(rankBox, 'strong', 'Exact rank sum · P ' + fmt(v.p) + ' · BH q ' + fmt(v.q));
                            add(rankBox, 'div', 'Cliff’s δ ' + fmt(v.delta) + ' · complete group higher in ' + v.wins + ' of ' + (v.wins + v.losses + v.ties) + ' cross-group comparisons · ' + v.ties + ' tied');
                            add(rankBox, 'div', 'Smallest attainable P for these ranks ' + fmt(v.min_p) + ' · ' + BigInt(v.allocations).toLocaleString('en') + ' allocations');
                            const detail = add(rankBox, 'details');
                            add(detail, 'summary', 'How the tests differ');
                            add(detail, 'div', 'Welch compares means. The two-sided rank test compares ordering under exchangeable group labels, preserving ties. Each test adjusts across genes separately.');
                            add(detail, 'div', v.welch_q05 + ' Welch and ' + v.q05 + ' rank results with BH q < 0.05 among ' + v.n_tested.toLocaleString('en') + ' genes.');
                            if (v.canonical === 'decimal_5') add(detail, 'div', 'Ties use the stored expression rounded to five decimals.');
                            const links405 = add(rankBox, 'div', null, 'display:flex;gap:.8em;flex-wrap:wrap');
                            for (const [k, label] of [['pairs', 'Donor ranks'], ['genes', 'All rank tests']]) link(links405, label + ' TSV ↓', rankURL(k + '.tsv')).download = '';
                          } catch {
                            if (!current()) return;
                            rankBox.textContent = 'Ranks unavailable. ';
                            const retry = add(rankBox, 'button', 'Retry');
                            retry.type = 'button';
                            retry.onclick = rank405;
                          }
                        };
                        rank405();
                        add(result401, 'div', 'Leaving out one incomplete record at a time · ' + fmt(d.leave_one_low) + ' to ' + fmt(d.leave_one_high));
                      } else add(result401, 'div', 'Descriptive only · fewer than three initial measurements in the incomplete group.');
                    }
                    if (d.missing_baseline) add(result401, 'div', 'Initial baseline missing for ' + d.missing_baseline + ' donors. Later measurements were not substituted.');
                    for (const item of d.patterns) if (item.missing_visits.length) add(result401, 'div', 'Missing ' + item.missing_visits.join(', ') + ' · ' + item.n);
                    if (d.context.length) add(result401, 'div', d.context.map(c => c.label + ' (' + c.n + ')').join(' · '));
                    add(result401, 'div', 'Missing expression records alone do not establish study withdrawal.');
                    const downloads = add(result401, 'div', null, 'display:flex;flex-wrap:wrap;gap:.4rem .9rem;margin-top:.5em');
                    for (const [k, label] of [['pairs', 'Baseline samples'], ['genes', 'All genes'], ['overlap', 'Shared baselines']]) link(downloads, label + ' TSV ↓', url401(k + '.tsv')).download = '';
                  };
                  let request401,
                    loaded401 = false;
                  sub401.ontoggle = async () => {
                    if (!sub401.open) {
                      request401?.abort();
                      return;
                    }
                    if (loaded401) return;
                    const current = request401 = new AbortController();
                    const valid = () => !current.signal.aborted && current === request401 && sub401.open && sub401.isConnected;
                    result401.textContent = 'Loading baseline…';
                    try {
                      const response = await fetch(url401('pair.json'), {
                        signal: current.signal
                      });
                      if (!response.ok) throw Error();
                      const d = await response.json();
                      if (d.code !== t.code || d.gene !== t.gene || d.main_n !== t.main_n || d.complete_n !== t.fixed_n) throw Error();
                      if (valid()) {
                        draw401(d);
                        loaded401 = true;
                      }
                    } catch {
                      if (valid()) result401.textContent = 'Could not load baseline. Reopen to retry.';
                    }
                  };
                }
                const peers = add(area, 'details');
                add(peers, 'summary', 'Other comparisons in this study (' + t.overlap.length + ')');
                for (const r of t.overlap) {
                  const row = add(peers, 'div', null, 'border-top:1px solid #b5cde1;padding:.35em 0');
                  link(row, r.label + ' ↗', '/assay?' + new URLSearchParams(self) + '#paired392?code=' + r.code);
                  add(row, 'div', 'Shared · ' + r.shared_donors + ' donors, ' + r.shared_arrays + ' arrays · complete follow-up ' + r.fixed_shared_donors + ' donors, ' + r.fixed_shared_arrays + ' arrays');
                }
              }
              sub.ontoggle = async () => {
                if (!sub.open) {
                  pending?.abort();
                  return;
                }
                if (shown) return;
                area.textContent = 'Checking visits…';
                const req = pending = new AbortController();
                const current = () => !req.signal.aborted && req === pending && sub.open && sub.isConnected;
                try {
                  const r = await fetch(path('pair.json'), {
                    signal: req.signal
                  });
                  if (!r.ok) throw Error();
                  const t = await r.json();
                  if (t.gene !== z.gene || t.code !== z.code || t.main.n !== z.n || t.main.p !== z.p || t.main.q !== z.q || t.main.effect !== z.effect) throw Error();
                  if (current()) {
                    show(t);
                    shown = true;
                  }
                } catch {
                  if (current()) area.textContent = 'Visit comparison unavailable. Reopen to retry.';
                }
              };
            }
            const trace = add(body, 'details', null, 'margin-top:.4em');
            add(trace, 'summary', 'Measurements and inclusion');
            if (z.arm) {
              add(trace, 'div', z.donors + ' participants in this arm · ' + z.only_first + ' later visit only · ' + z.only_second + ' earlier visit only · ' + z.neither + ' neither visit');
              add(trace, 'div', z.project + ' · ' + z.unique_paired_donors + ' of ' + z.case_donors + ' patients in at least one study comparison');
            } else add(trace, 'div', z.donors + ' donor codes · ' + z.ambiguous + ' ambiguous · ' + z.duplicate_side + ' duplicate · ' + z.missing_side + ' incomplete · ' + z.omitted_unlinked + ' unlinked measurements excluded');
            const wrap = add(trace, 'div', null, 'overflow:auto;max-height:18em');
            const t = add(wrap, 'table');
            for (const [i, cells] of [['Donor', z.first_label, z.second_label, 'Difference'], ...z.pairs.map(r => [r.donor, r.sample_first + ' · ' + fmt(r.value_first), r.sample_second + ' · ' + fmt(r.value_second), fmt(r.difference)])].entries()) {
              const row = add(t, 'tr');
              cells.forEach(c => add(row, i ? 'td' : 'th', c));
            }
            add(body, 'div', z.note);
            const src = link(body, z.project + ' · ' + z.code_field + ' ↗', z.source_url);
            src.target = '_blank';
            src.rel = 'noopener noreferrer';
          }
          async function load() {
            active?.abort();
            const req = active = new AbortController();
            const current = () => active === req && !req.signal.aborted && fold.isConnected && fold.open;
            const get = async (name, d) => {
              const r = await fetch(url(name, d), {
                signal: req.signal
              });
              if (!r.ok) throw Error();
              return r.json();
            };
            body.textContent = 'Loading pairs…';
            done = false;
            try {
              if (!opts) {
                const data = await get('options.json', {});
                if (!current()) return;
                opts = data.comparisons;
                const holder = add(control, 'label', 'Paired contrast ');
                select = add(holder, 'select', null, 'max-width:100%;width:39rem');
                for (const r of opts) add(select, 'option', r.original ? r.first_label + ' − ' + r.second_label + ' · ' + r.population : r.label).value = r.code;
                select.onchange = () => {
                  initial = null;
                  load();
                };
                if (initial) {
                  if (!opts.some(v => v.code === initial)) {
                    select.selectedIndex = -1;
                    body.textContent = 'Choose a listed contrast.';
                    return;
                  }
                  select.value = initial;
                }
              }
              if (!select.value) {
                body.textContent = 'Choose a listed contrast.';
                return;
              }
              const z = await get('pair.json', {
                code: select.value,
                gene: label
              });
              if (!current()) return;
              render(z);
              done = true;
            } catch {
              if (!current()) return;
              body.textContent = 'Could not load the paired measurements. ';
              const retry = add(body, 'button', 'Retry');
              retry.type = 'button';
              retry.onclick = load;
            }
          }
          fold.ontoggle = () => {
            if (!fold.open) active?.abort();else if (!done) load();
          };
          if (hash) {
            fold.open = true;
            requestAnimationFrame(() => fold.isConnected && fold.scrollIntoView({
              block: 'start'
            }));
          }
        }
        function audit384(params) {
          const index = {
            "m1031_7cc2ece29571": ["Sex"],
            "m1104_514ba8a5c9e2": ["Disease", "Sample group", "Sex", "Study contrast ar1084"],
            "m1203_16c8bfa5582f": ["Sex"],
            "m1266_2d1e88375364": ["Disease", "Sample group", "Study contrast ar1099"],
            "m1266_bb62350e191e": ["Disease", "Sample group"],
            "m1295_52c827c5610b": ["Condition", "Sample group", "Study contrast br34"],
            "m1321_bc425cec4a17": ["Sex"],
            "m1485_ee03aa0d3448": ["Disease", "Sample group", "Sex"],
            "m1486_9d86a2d4e043": ["Disease", "Sample group", "Study contrast ar927", "Study contrast ar928", "Study contrast ar929", "Study contrast ar930"],
            "m1491_210ff90769ea": ["Disease", "Sample group", "Study contrast ar931", "Study contrast ar932", "Study contrast ar933"],
            "m831_ce32c2d56bad": ["Sex"]
          };
          if (!index[params.key]?.includes(params.field)) return;
          const make = (tag, text, parent) => {
            const el = document.createElement(tag);
            if (text != null) el.textContent = text;
            parent.append(el);
            return el;
          };
          const args = new URLSearchParams();
          for (const name of ['idx', 'key', 'field', 'gene', 'gene2']) if (params[name]) args.set(name, params[name]);
          const url = type => '/api/partial384/trace.' + type + '?' + args;
          const draw = $('draw');
          const fold = document.createElement('details');
          draw.prepend(fold);
          fold.dataset.donors384 = '';
          fold.style.cssText = 'line-height:1.55;overflow-wrap:anywhere;border-block:1px solid #b5cde1;padding:.6rem;margin:.6rem 0;background:#f4f9fd;scroll-margin-top:7rem';
          const head = make('summary', 'Donor counts and tests · GEO metadata', fold);
          head.style.cssText = 'font-weight:bold;color:#124f79;cursor:pointer';
          const panel = make('div', '', fold);
          let done = false,
            active;
          const f = x => Number.isFinite(x) ? String(+x.toPrecision(4)) : '—';
          function show(d) {
            panel.replaceChildren();
            const pair = d.kind === 'correlation';
            const title = d.labels.join(' × ') + ' · ' + d.field + (d.population ? ' · ' + d.population : '');
            const link = make('a', title + ' ↗', panel);
            const href = new URLSearchParams(args);
            href.set('mode', 'expression');
            if (pair) href.set('pair275', '1');
            link.href = '/assay?' + href + '#donors384';
            link.style.fontWeight = 'bold';
            const controls = make('div', '', panel);
            controls.style.cssText = 'display:flex;flex-wrap:wrap;gap:1em';
            const tab = make('a', 'Donor tests TSV ↓', controls);
            tab.href = url('tsv');
            tab.download = '';
            const geo = make('a', d.project + ' · ' + d.code_field + ' ↗', controls);
            geo.href = d.source_url;
            geo.target = '_blank';
            geo.rel = 'noopener noreferrer';
            make('div', d.annotation, panel);
            const rows = pair ? d.arms : d.pairs;
            const byName = new Map(d.arms.map(a => [a.arm, a]));
            const arms = make('div', '', panel);
            for (const a of d.arms) {
              const s = a.source;
              make('div', a.arm + ' · ' + s.n + ' donors from ' + s.columns_used + ' measurements' + (a.recovered ? ' · ' + a.recovered + ' linked by GEO' : '') + (s.columns_omitted ? ' · ' + s.columns_omitted + ' unlinked excluded' : '') + (s.columns_missing ? ' · ' + s.columns_missing + ' missing' : ''), arms);
            }
            const line = (root, r, mode) => {
              const box = make('div', '', root);
              box.style.cssText = 'border-top:1px solid #c5dbe9;padding:.45em 0';
              box.dataset.mode384 = mode;
              const stats = r[mode];
              const fmtN = arm => arm[mode].n + (arm[mode].unit !== 'donor' ? ' ' + arm[mode].unit : '');
              const compare = pair ? r.arm + ' (n = ' + fmtN(r) + ')' : r.a + ' − ' + r.b + ' (n = ' + fmtN(byName.get(r.a)) + ' vs ' + fmtN(byName.get(r.b)) + ')';
              make('strong', compare, box);
              if (stats.status === 'tested') {
                const estimate = pair ? 'Spearman ρ ' + f(stats.rho) : 'Mean difference ' + f(stats.effect) + ' · 95% CI [' + f(stats.lo) + ', ' + f(stats.hi) + ']';
                make('div', estimate + ' · P ' + f(stats.p) + ' · Holm P ' + f(stats.holm), box);
              } else make('div', {
                constant_profile: 'Constant profile',
                fewer_than_three_joint_units: 'Fewer than three complete pairs',
                fewer_than_three_finite_units: 'Fewer than three units in one group',
                zero_or_invalid_standard_error: 'No estimable standard error'
              }[stats.reason] || 'No test', box);
            };
            make('div', d.method + ' · Holm within ' + (pair ? 'groups' : 'contrasts') + ' for this selection', panel);
            for (const r of rows) line(panel, r, 'source');
            const details = make('details', '', panel);
            make('summary', 'Compare sample definitions', details);
            for (const mode of ['known', 'current']) {
              make('b', mode === 'current' ? 'Legacy calculation · may include unlinked measurements' : 'Previously coded donors only', details);
              for (const r of rows) line(details, r, mode);
            }
          }
          fold.ontoggle = async () => {
            if (!fold.open) {
              active?.abort();
              return;
            }
            if (done) return;
            panel.textContent = 'Loading donor estimates…';
            const req = active = new AbortController();
            try {
              const res = await fetch(url('json'), {
                signal: req.signal
              });
              if (!res.ok) throw Error();
              const d = await res.json();
              if (!fold.isConnected || !fold.open || req !== active) return;
              show(d);
              done = true;
            } catch {
              if (!req.signal.aborted && fold.isConnected) panel.textContent = 'Donor estimates unavailable for this selection.';
            }
          };
          if (location.hash === '#donors384') {
            fold.open = true;
            requestAnimationFrame(() => fold.isConnected && fold.scrollIntoView({
              block: 'start'
            }));
          }
        }
        async function draw() {
          const ticket = ++seq;
          if (!score) gene = $('x').value.trim();
          second = $('y').value.trim();
          let params = {
            ...base(),
            view: 'trace',
            gene: score ? 'SET.' + set : gene,
            gene2: second,
            field: group,
            ...(second && !m.strata274?.includes(group) ? {
              by275: '1'
            } : {})
          };
          if (m.lookup387) {
            const parent = $('draw');
            parent.parentElement.querySelector('[data-alias387]')?.remove();
            const options = document.createElement('div');
            options.dataset.alias387 = '';
            let pending = false;
            for (const field of score ? ['y'] : ['x', 'y']) {
              const fieldEl = $(field);
              const output = options387(options, fieldEl.value, key => {
                fieldEl.value = key;
                draw();
              });
              if (output) {
                pending = true;
                break;
              }
            }
            if (options.childElementCount) parent.before(options);
            if (pending) {
              parent.replaceChildren();
              return;
            }
          }
          $('draw').textContent = 'Loading…';
          try {
            let z = await get(params);
            if (ticket !== seq) return;
            const shown = z.units389 || z.units274 || s;
            const pair = z.series.length > 1,
              units = score ? 'Mean z score' : m.units;
            const labs = z.labels.map((s, i) => s + ' · ' + (i ? m.units : units));
            const summary = pair ? 'Spearman ρ = ' + fmt(z.rho) + ' · P = ' + fmt(z.p) + ' · n = ' + fmt(z.n) : 'Box IQR · line median · whiskers range';
            const matched = z.counts.flatMap((n, i) => n > 1 ? [esc(z.labels[i]) + ' · median of ' + fmt(n) + (m.gene_level && !m.model_matrix ? ' probes' : ' features')] : []);
            const detail = score ? esc(z.counts[0] + ' of ' + m.scores[+set].total + ' genes used. ' + m.scores[+set].genes.join(', ')) : matched.join(' · ');
            $('draw').innerHTML = (z.source389 ? '<p data-donor389>' + esc(z.source389) + ' ' + link({
              ...params,
              data389: 'assignments'
            }, 'Donor map TSV') + '</p>' : '') + '<div class="bk-plots"><div data-bk="figure"></div><div><h4>' + esc(z.labels.join(' vs ')) + '</h4>' + evidence274(z, params, score) + note((z.units274 ? '' : summary + ' &nbsp; ') + link(params, 'Values TSV')) + table([z.source389 ? 'Donor' : z.unassigned275 != null ? 'ID' : z.units274 && shown[0]?.unit === 'donor' ? 'Donor' : 'Sample', z.units389 || z.units274 ? 'Group' : group ? pretty(group) : 'Donor', ...z.labels], shown.map((v, i) => [v.id, z.unassigned275 != null && !group ? 'All samples' : v[group || 'donor'] || (group ? 'Unlinked' : '–'), ...z.series.map(a => a[i])])) + '</div></div>' + (detail ? note(detail) : '');
            if (!score) audit384(params);
            if (!score && !pair) paired392(params, z.labels[0]);
            if (!score) example281($('draw'), params, z);
            if (pair && z.profile284 && window.View71) {
              const figure = $('figure');
              const ask = document.createElement('button');
              ask.type = 'button';
              ask.dataset.profile284 = '';
              ask.className = 'ask72';
              ask.textContent = 'Explain correlations';
              ask.title = 'HiMOAgent';
              const controls = [score ? $('set') : $('x'), $('y'), $('group')].filter(Boolean);
              const values = controls.map(el => el.value.trim());
              const current = () => ticket === seq && ask.isConnected && controls.every((el, i) => el.isConnected && el.value.trim() === values[i]);
              const target = $('draw').querySelector('[data-link274]');
              if (target) {
                target.parentElement.append(ask);
                const view = {
                  kind: 'profile284',
                  token: z.profile284
                };
                const caption = [z.labels.join(' × '), group, m.project].filter(Boolean).join(' · ');
                const sync = () => {
                  ask.disabled = !current();
                  window.View71.sync();
                };
                window.View71.set(figure, view, caption, current);
                const ctl = new AbortController();
                for (const el of controls) el.addEventListener('input', sync, {
                  signal: ctl.signal
                });
                const clean = new MutationObserver(() => {
                  if (!ask.isConnected) {
                    clean.disconnect();
                    ctl.abort();
                    window.View71.sync();
                  }
                });
                clean.observe(root, {
                  childList: true,
                  subtree: true
                });
                ask.onclick = () => {
                  if (current()) window.askProfile284?.(view.token);
                };
                if (z.member288) {
                  const check = document.createElement('button'),
                    section = document.createElement('section');
                  const gene288 = z.member288;
                  check.textContent = 'Check without ' + gene288;
                  check.type = 'button';
                  check.dataset.check288 = '';
                  check.className = 'ask72';
                  check.title = gene288 + ' contributes to this score. Recalculate the correlations after removing it.';
                  section.dataset.sensitivity288 = '';
                  section.setAttribute('aria-live', 'polite');
                  section.style.cssText = 'font-size:15px;line-height:1.5;color:#112741;min-width:0;max-width:100%;overflow-wrap:anywhere';
                  target.parentElement.append(check);
                  const container = $('draw');
                  container.querySelector('.bk-plots').after(section);
                  let pending = false,
                    done = false;
                  const valid = () => current() && section.isConnected;
                  const changed = () => {
                    check.disabled = pending || !valid();
                    section.hidden = !valid();
                  };
                  for (const el of controls) el.addEventListener('input', changed, {
                    signal: ctl.signal
                  });
                  const num = v => v == null ? '–' : v !== 0 && Math.abs(v) < .0001 ? Number(v).toExponential(2) : String(+Number(v).toPrecision(Math.abs(v - .05) < .0001 ? 6 : 4));
                  const cell = (r, k) => num(r['before_' + k]) + ' → ' + num(r['after_' + k]);
                  function matched291(rows) {
                    // Keep the original S288 table and TSV intact. Only display the
                    // new estimates when both series use verified common columns.
                    const changed = rows.filter(r => r.joint_changed === true);
                    if (!changed.length) return '';
                    const count = x => Number.isSafeInteger(x) && x >= 0;
                    const test = (r, side) => {
                      const k = 'joint_' + side + '_';
                      const v = r[k + 'rho'],
                        p = r[k + 'p'],
                        h = r[k + 'holm'];
                      return v == null && p == null && h == null ? !!r[k + 'reason281'] : r.joint_n >= 3 && [v, p, h].every(Number.isFinite) && Math.abs(v) <= 1 && 0 <= p && p <= h && h <= 1;
                    };
                    const complete = rows.every(r => ['donor', 'measurement'].includes(r.unit) && [r.before_columns, r.after_columns, r.joint_columns, r.joint_n].every(count) && r.before_columns >= r.before_n && r.after_columns >= r.after_n && r.joint_columns <= Math.min(r.before_columns, r.after_columns) && r.joint_n === r.shared_samples && r.joint_n <= Math.min(r.common, r.joint_columns) && r.joint_changed === (r.joint_columns !== r.before_columns || r.joint_columns !== r.after_columns) && test(r, 'before') && test(r, 'after'));
                    if (!complete) return '';
                    const matched = (r, key) => num(r['joint_before_' + key]) + ' → ' + num(r['joint_after_' + key]);
                    const reason = r => {
                      const a = r.joint_before_reason281,
                        b = r.joint_after_reason281;
                      return a === b ? a || '' : [a ? 'Original · ' + a : '', b ? 'Without ' + gene288 + ' · ' + b : ''].filter(Boolean).join(' / ');
                    };
                    const unit = r => (r.unit === 'donor' ? 'donor' : 'measurement') + (r.joint_n === 1 ? '' : 's');
                    const heading = ['Group', 'Used columns', 'Shared columns', 'Matched units', 'Spearman ρ', 'P', 'Holm P'];
                    if (changed.some(reason)) heading.push('Unavailable');
                    const values = changed.map(r => [pretty(r.arm), r.before_columns + ' → ' + r.after_columns, String(r.joint_columns), r.joint_n + ' ' + unit(r), matched(r, 'rho'), matched(r, 'p'), matched(r, 'holm'), reason(r)].slice(0, heading.length));
                    const same = changed.every(r => r.unit === 'donor' && r.before_n === r.joint_n && r.after_n === r.joint_n);
                    const note = (same ? 'Same donors, different columns.' : 'Complete observations changed.') + (rows.length > changed.length ? ' Only affected groups shown.' : '');
                    const compact = values.map(v => '<section><strong>' + esc(v[0]) + '</strong> · ' + esc(v[3]) + [1, 2, 4, 6, 5, ...(v[7] ? [7] : [])].map(i => '<div><span>' + heading[i] + '</span><span>' + esc(v[i]) + '</span></div>').join('') + '</section>').join('');
                    return '<div data-joint291 style="margin:.6em 0 .35em;border-top:1px solid #b6cde1;padding-top:.45em">' + '<div style="display:flex;flex-wrap:wrap;gap:0 12px;margin-bottom:.3em"><strong>Matched columns · Original → without ' + esc(gene288) + '</strong><span>' + note + '</span></div>' + '<style>[data-joint291] td:last-child{white-space:normal;overflow-wrap:anywhere}@media(max-width:740px){[data-sensitivity288] .compact288 section>div{padding-inline-end:54px}[data-joint291]>.bk-scroll{display:none}[data-joint291] .compact288 section>div>span:last-child{max-width:68%;text-align:right}}</style>' + table(heading, values) + '<div class="compact288">' + compact + '</div></div>';
                  }
                  function display288(resp) {
                    const meta = resp.meta;
                    const rows = resp.rows;
                    if (!meta || meta.gene !== gene288) throw Error('The scored member could not be matched.');
                    section.style.borderTop = '1px solid #b6cde1';
                    if (resp.reason) {
                      section.innerHTML = '<p><strong>Without ' + esc(gene288) + '</strong> · ' + esc(resp.reason) + '</p>';
                    } else {
                      if (!rows.length || !rows.every((r, i) => r.arm === z.by_arm[i].arm && r.before_n === z.by_arm[i].n && r.before_rho === z.by_arm[i].rho)) throw Error('The original analysis changed. Replot to continue.');
                      const moved = rows.some(r => r.common !== r.before_n || r.common !== r.after_n || r.changed);
                      const common291 = matched291(rows);
                      const tag = rows.map(r => [r.arm, r.unit === 'donor' ? 'Donors' : 'Measurements', r.before_n + ' → ' + r.after_n, r.common, cell(r, 'rho'), cell(r, 'p'), cell(r, 'holm'), r.after_reason281 || '']);
                      const last = tag.some(r => r[7]);
                      const labels288 = ['Group', 'Unit', 'Complete', 'In both', 'Spearman ρ', 'P', 'Holm P', ...(last ? ['After exclusion'] : [])];
                      const compact = '<style>.compact288{display:none}@media(max-width:740px){[data-sensitivity288]>.bk-scroll{display:none}.compact288{display:block}.compact288 section{border-top:1px solid #c9dded;padding:7px 2px}.compact288 section>div{display:flex;flex-wrap:wrap;justify-content:space-between;gap:0 10px;font-variant-numeric:tabular-nums}}</style><div class="compact288">' + tag.map(row => '<section><strong>' + esc(pretty(row[0])) + '</strong> · ' + esc(row[1]) + [4, 6, 5, 2, 3, ...(row[7] ? [7] : [])].map(j => '<div><span>' + labels288[j] + '</span><span>' + esc(row[j]) + '</span></div>').join('') + '</section>').join('') + '</div>';
                      section.innerHTML = '<div class="bk-line"><strong>Original → without ' + esc(gene288) + '</strong><span>' + meta.before + ' → ' + meta.after + ' genes</span><button data-table288 type="button" class="ask72">Sensitivity TSV</button></div>' + table(labels288, tag.map(r => last ? r : r.slice(0, 7))) + compact + (common291 || (moved ? '<div>Complete observations changed. Check the number present in both analyses.</div>' : '')) + '<details><summary>Score coverage</summary><div>Across the full matrix, ' + meta.finite_before + ' → ' + meta.finite_after + ' of ' + meta.columns + ' samples met coverage (' + meta.columns_lost + ' lost, ' + meta.columns_gained + ' gained). Each group uses complete observations for both variables.</div>' + '<div>All measurements of ' + esc(gene288) + ' were removed from the score. The reduced signature requires ' + meta.minimum + ' of ' + meta.total_after + ' defined genes, with at least ' + meta.minimum_per_column + ' of the ' + meta.after + ' scored genes observed per sample. Holm correction is applied separately within each set of group tests.</div>' + (common291 ? '<div>The matched check shows groups with changed columns. Within each unit, both scores and the measured feature use only columns complete in both analyses. Standardization still uses the full matrix. Each Holm correction includes all estimable groups for that score. The P values test each correlation separately.</div>' : '') + '</details>';
                      section.querySelector('[data-table288]').onclick = () => saveRows('HiMOHub_' + gene288 + '_sensitivity', rows.map(r => ({
                        matrix: k,
                        grouping: params.field,
                        measured: z.labels[1],
                        ...meta,
                        ...r,
                        link: resp.url || ''
                      })));
                    }
                    if (resp.profile284) {
                      view.token = resp.profile284;
                      window.View71.set(figure, view, caption + ' · without ' + gene288, current);
                      target.setAttribute('href', resp.url);
                      ask.textContent = 'Explain check';
                    }
                    done = true;
                    check.hidden = true;
                  }
                  check.onclick = async () => {
                    if (!valid() || pending || done) return;
                    pending = true;
                    changed();
                    section.textContent = 'Checking the original score…';
                    try {
                      const resp = await get({
                        ...params,
                        without288: gene288
                      });
                      if (valid()) display288(resp);else section.textContent = '';
                    } catch (err) {
                      if (valid()) section.textContent = err.message;
                    } finally {
                      pending = false;
                      changed();
                    }
                  };
                  const live = new URLSearchParams(location.search);
                  const actual = new URL(target.href).searchParams;
                  if (live.get('without288') === gene288 && live.getAll('without288').length === 1 && [...actual].every(([k, v]) => live.get(k) === v && live.getAll(k).length === 1)) check.click();
                }
              }
            }
            if (!score && catalog251[k] && state251?.selected === gene && state251.key === k) context251($('draw'));
            if (pair) $('figure').innerHTML = chart(shown, z.series[0], z.series[1], labs, group);else window.Box59.render($('figure'), {
              samples: shown,
              values: z.series[0],
              label: z.labels[0],
              field: group,
              units,
              stats: z.stats,
              filename: ['HiMOHub', idx, k, group || 'all', z.labels[0]].join('_')
            });
          } catch (e) {
            if (ticket === seq) {
              $('draw').innerHTML = err(e);
              if (catalog251[k] && !score) for (const q of new Set([gene, second].filter(Boolean))) offer251($('draw'), q);
            }
          }
        }
        bind('group', group, v => {
          group = v;
          if (m.strata274?.includes(v)) carry274 = {
            field: v
          };else if (carry274) carry274 = v ? {
            field: v
          } : null;
          draw();
        });
        bind('set', set || '0', v => {
          set = v;
          draw();
        });
        if (!set) set = '0';
        if (m.lookup387) body.querySelectorAll('input').forEach(el => el.addEventListener('input', () => body.querySelector('[data-alias387]')?.remove()));
        $('plot').onclick = draw;
        body.querySelectorAll('input').forEach(el => el.onkeydown = e => {
          if (e.key === 'Enter') draw();
        });
        body.querySelectorAll('[data-gene]').forEach(el => el.onclick = e => {
          e.preventDefault();
          $(score ? 'y' : 'x').value = el.dataset.gene;
          draw();
        });
        draw();
        return;
      }
      const path = tab === 'pathways',
        feature = tab === 'features',
        array107 = feature && m.gene_level && !m.model_matrix,
        fields = Object.keys(m.fields).filter(f => m.fields[f].length > 1);
      if (!fields.includes(group) && fields.length) group = fields[0];
      let ls = m.fields[group] || [];
      if (!ls.includes(a)) a = ls[0];
      if (!ls.includes(b) || a === b) b = ls[1];
      body.innerHTML = (feature ? '' : '<div class="bk-line">' + sel('de', 'Project comparison', data.comparisons.map(r => opt(r.key, window.bkSource258(root.study258, r.key).label + ' · ' + r.key + ' · ' + r.name + ' · ' + size267(r))).join('')) + '</div>' + (custom ? '<div class="bk-line">' + sel('fld', 'Compare by', opts(fields)) + sel('a', 'Group 1', opts(ls)) + sel('b', 'Group 2', opts(ls)) + button('go', 'Compare') + '</div>' + note('Exploratory test across observed columns. Fully paired donors use paired tests. Other groups use Welch tests. Verify independence and potential confounders before interpretation.') : '<div data-origin258 style="overflow-wrap:anywhere;margin:.45rem 0;line-height:1.5">' + window.bkSource258(root.study258, de).note + '</div>')) + '<div class="bk-line">' + (array107 ? sel('scope107', 'Show', opt('gene_features', 'Genes (' + fmt(m.mapped_genes) + ')') + opt('probe_features', 'Source probes (' + fmt(m.measured) + ')')) : '') + (path ? sel('lib', 'Library', opt('', 'All') + opts(data.libraries)) + sel('rank', 'Order', opt('', 'Signed ranks') + opt('ora', 'Overrepresentation')) : '') + '<input type="search" data-bk="term" placeholder="' + (path ? 'Pathway' : array107 ? 'Gene or probe ID' : m.target_kind ? 'Target or probe ID' : 'Gene or feature') + '" value="' + esc(term) + '">' + button('search', 'Search') + '</div>' + (array107 && pick111 ? block('select111', '<div class="bk-line">' + button('compare111', 'Compare selected') + button('clear111', 'Clear selection') + '</div>' + block('picked111')) : '') + block('table') + (path ? note('Rank r compares signed −log₁₀(P) in each set against the remaining tested genes. ORA uses overlap with genes at FDR &lt; 0.05. Each test family is BH-adjusted over all eligible sets before display filters. Sets need at least five uniquely mapped genes.') : '');
      if ($('de')) {
        $('term').maxLength = 256;
        $('de').parentElement.style.cssText = 'min-width:0;max-width:100%;flex-wrap:wrap';
        $('de').style.cssText = 'min-width:0;max-width:100%;text-overflow:ellipsis';
      }
      if (m.lookup387) body.querySelectorAll('input').forEach(el => el.addEventListener('input', () => body.querySelector('[data-alias387]')?.remove()));
      const draw111 = array107 && pick111 ? featurePicker111() : null;
      async function page(offset = 0) {
        let ticket = ++seq;
        term = $('term').value;
        if (draw111) {
          if (term !== pick111.term) offset = 0;
          pick111.term = term;
          pick111.offset = offset;
        }
        const p = {
          ...base(),
          view: array107 ? featureView107 : tab,
          term,
          ...(!feature ? {
            de: custom ? 'custom' : de,
            ...(custom ? {
              field: group,
              a,
              b
            } : {})
          } : {}),
          ...(path ? {
            library,
            rank
          } : {})
        };
        $('table').textContent = 'Loading results…';
        try {
          let z = await get({
            ...p,
            offset
          });
          if (ticket !== seq) return;
          let c = z.meta;
          $('table').innerHTML = (feature ? '' : note('<b>' + esc(c.name) + '</b> · ' + esc(c.method) + ' · ' + esc(c.scale) + ' · ' + size267(c)) + note267(c, path)) + '<div class="bk-line">' + button('prev', 'Previous') + button('next', 'Next') + ' ' + (z.n ? fmt(offset + 1) + '–' + fmt(offset + z.rows.length) + ' of ' + fmt(z.n) : path && z.total === 0 ? 'No archived enrichment' : 'No matching rows') + ' ' + link(p, array107 ? featureView107 === 'gene_features' ? 'Filtered gene TSV' : 'Filtered probe TSV' : 'Download filtered TSV') + review267(p, z) + '</div>' + table(z.columns, z.rows);
          if (array107) $('table').querySelectorAll('tbody tr').forEach((tr, j) => {
            const col = featureView107 === 'gene_features' ? 0 : 2,
              value = z.rows[j][col];
            if (!value || value.length > 128) return;
            const a = document.createElement('a');
            a.href = '#';
            a.textContent = value;
            a.title = 'Plot expression';
            const source381 = z.explicit381?.[z.rows[j][3]];
            if (source381) a.title = 'Plot ' + source381;
            a.onclick = e => {
              e.preventDefault();
              gene = source381 || value;
              second = '';
              tab = 'expression';
              paint();
            };
            tr.cells[col].replaceChildren(a);
          });
          if (z.source381 && array107 && featureView107 === 'gene_features') {
            const {
              source,
              row,
              symbol
            } = z.source381;
            const box = document.createElement('div');
            box.className = 'bk-line';
            box.dataset.source381 = '';
            for (const [key, title] of [[source, source + ' · source row ' + row], [symbol, symbol + ' · gene']]) {
              const button = document.createElement('button');
              button.type = 'button';
              button.textContent = title;
              button.onclick = () => {
                gene = key;
                second = '';
                tab = 'expression';
                paint();
              };
              box.append(button);
            }
            $('table').prepend(box);
          }
          if (m.lookup387 && array107 && term && $('term').value === term) {
            const options = document.createElement('div');
            options.dataset.alias387 = '';
            options387(options, term, key => {
              $('term').value = key;
              page();
            });
            if (options.childElementCount) $('table').prepend(options);
          }
          if (draw111) draw111(z);
          $('prev').disabled = !offset;
          $('next').disabled = offset + z.rows.length >= z.n;
          $('prev').onclick = () => page(offset - 30);
          $('next').onclick = () => page(offset + 30);
        } catch (e) {
          if (ticket === seq) $('table').innerHTML = err(e);
        }
      }
      bind('de', custom ? 'custom' : de, v => {
        custom = v === 'custom';
        if (!custom) de = v;
        term = '';
        paint();
      });
      bind('fld', group, v => {
        group = v;
        paint();
      });
      bind('a', a, v => {
        if (v === b) b = a;
        a = v;
        paint();
      });
      bind('b', b, v => {
        if (v === a) a = b;
        b = v;
        paint();
      });
      if ($('go')) $('go').onclick = () => page();
      bind('scope107', featureView107, v => {
        if (draw111) {
          pick111.level = v === 'gene_features' ? 'gene' : 'probe';
          pick111.picks.clear();
          pick111.offset = 0;
          term = pick111.term = $('term').value;
          paint();
        } else {
          featureView107 = v;
          page();
        }
      });
      bind('lib', library, v => {
        library = v;
        page();
      });
      bind('rank', rank, v => {
        rank = v;
        page();
      });
      $('search').onclick = () => page();
      $('term').onkeydown = e => {
        if (e.key === 'Enter') page();
      };
      if (!custom || feature) page(draw111 ? pick111.offset : 0);
    }
    return open(par.get('key') || '');
  };
})();
