'use strict';

window.models243 = function () {
  const [projects, contrasts, populations, packed] = [[[1, "CELLxGENE/8fbed309-d3d4-441b-b3ff-e2dcbcec2d35", "sc_de107e441d3d3e5fc5f7"], [2, "CELLxGENE/b61a921b-7fa3-4b42-b455-aaaf32447920", "sc_ea244de8810ec1198e50"], [4, "CELLxGENE/a199ca73-035d-44e2-9893-4c493151db21", "sc_3866bb31069a95ca6faa"], [5, "HCA/cdabcf0b-7602-4abf-9afb-3b410e545703", "sc_17e9f4e21bf9a9ec38cf"], [6, "CELLxGENE/9fcb0b73-c734-40a5-be9c-ace7eea401c9", "sc_d8bd0796a17f830000f0"], [9, "CELLxGENE/fe7aae33-6f7c-41a5-8d29-9996a9ddf1ab", "sc_c46a06fa5c1bfc6a1012"], [10, "CELLxGENE/0e5c75da-7bc9-4a2c-83fc-ef1e378bd5f9", "sc_1fd70461a2174d4bbc87"], [11, "CELLxGENE/789ad837-9bf5-436c-9b60-9f1153546e4c", "sc_9c2a1b2ac963b9ac29fb"], [12, "CELLxGENE/9bfecd44-e6b5-4072-9b64-cb7f0a117f88", "sc_cb6789a1e9fd845ec26d"], [13, "CELLxGENE/b0ef440b-e303-4ad2-ada8-ce13336280ba", "sc_5e8fcc7c552aca0e360c"], [15, "CELLxGENE/df1edb87-e512-43ae-b5f4-cb179cfc2bb4", "sc_b27f1ebe2634c9746de4"], [16, "CELLxGENE/e365d9c0-f30c-48b5-9839-f93ee12f9013", "sc_0c02dbda06b75edd1991"], [17, "CELLxGENE/218acb0f-9f2f-4f76-b90b-15a4b7c7f629", "sc_2e05244392d55d156aa4"], [18, "CELLxGENE/5e9d9956-b1f8-4b59-9c67-91d13b47c8bd", "sc_1fd70461a2174d4bbc87"], [19, "CELLxGENE/a37f857c-779f-464e-9310-3db43a1811e7", "sc_3250ea29174b41621baa"], [20, "CELLxGENE/0f4865d5-8000-4f68-8ac7-f5efea9e5e70", "sc_3250ea29174b41621baa"], [21, "CELLxGENE/fe4b89d5-461e-440c-a5a8-621b37b122c0", "sc_3250ea29174b41621baa"], [25, "CELLxGENE/37a17b78-4864-4a42-b67b-31c00962795a", "sc_90272ebf229147f8cc3f"], [26, "CELLxGENE/5c97eeeb-7e52-44b3-b010-b832b1f5424c", "sc_22d6ec7bf6e1c7c036fe"], [27, "CELLxGENE/b796f27e-e191-4f2d-b40c-e6ac58163b4e", "sc_30ccbdd9b0439d350aba"], [28, "CELLxGENE/8e47ed12-c658-4252-b126-381df8d52a3d", "sc_b3b29be9786932c28c16"], [29, "GEO/GSE212837", "sc_81ecddc45d9609fa0827"], [30, "CELLxGENE/3d8d8c97-9c3b-4743-881d-40a5f42fa560", "sc_dc15d9c43b4e13b9d10a"], [31, "CELLxGENE/f2b69d9b-9f75-4a76-8c50-e44774680a7d", "sc_88667baac2251eb3e6b0"], [32, "CELLxGENE/ee782eb7-51c5-4742-ad1c-fb52ebea9719", "sc_f077efa430ee5cbee4b8"], [33, "CELLxGENE/4b6af54a-4a21-46e0-bc8d-673c0561a836", "sc_520c91799692411c9b98"], [34, "CELLxGENE/1e5bd3b8-6a0e-4959-8d69-cafed30fe814", "sc_520c91799692411c9b98"], [36, "CELLxGENE/d18736c3-6292-4379-919a-d6d973204c87", "sc_40d8dc7e27ec0047cd7d"], [38, "CELLxGENE/2dc198e1-e0a6-4e88-b7a3-4b66be7e4a4a", "sc_5b74f9aa407a26fa9a23"], [41, "CELLxGENE/9f222629-9e39-47d0-b83f-e08d610c7479", "sc_ebfe473e6f29d3c9900c"], [42, "GEO/GSE136831", "sc_b6599964c8d3c5ca3dd8"], [43, "GEO/GSE180759", "sc_507772ac2bc69c95a720"], [44, "CELLxGENE/19053a82-9c89-4fb8-bd19-d7b1800b0b7b", "sc_d16062d4661957c4b079"], [45, "GEO/GSE302339", "sc_5680b00cf226b001710c"], [47, "GEO/GSE307297", "sc_dee9a204a0e3bbdb94ff"], [48, "GEO/GSE173706", "sc_c38994bac4960c138d46"], [49, "ArrayExpress/E-MTAB-14039", "sc_32b7299663214ce6e4da"], [50, "GEO/GSE194078", "sc_6ed9303db2997702c93b"], [51, "GEO/GSE266616", "sc_43c9f860acfa5b0d579d"], [52, "GEO/GSE231993", "sc_61a7d25077a0399663af"], [54, "GEO/GSE298578", "sc_3d36d8088798d0c441c8"], [55, "GEO/GSE227781", "sc_ddeb93dc6f992aebe1db"], [56, "GEO/GSE244515", "sc_ee9711e37763dda7c284"], [58, "GEO/GSE270667", "sc_f3785597a22e13a63d0a"], [59, "GEO/GSE253568", "sc_6bbd4744c203b21c324a"], [60, "GEO/GSE309906", "sc_36537cc5c9098a28b357"], [62, "GEO/GSE303481", "sc_cf0bfde7872df774fb71"], [63, "GEO/GSE354519", "sc_74d8641516ab7db8b2e4"], [64, "HCA/2b81ecc4-6ee0-438f-8c5b-c10b2464069e", "sc_5a6ce9e0fb6e412c30d8"], [66, "DDBJ GEA/E-GEAD-872", "sc_8bfec01a5b2aacccfd12"], [67, "GEO/GSE159354", "sc_d95e2e09cf52023a061f"], [68, "GEO/GSE282122", "sc_8d44e4602e29e0b5ba58"], [69, "GEO/GSE133028", "sc_039f9ac7511e3fe68c28"], [70, "GEO/GSE233844", "sc_d37bf5ce468255e093dd"], [72, "GEO/GSE278330", "sc_18b0b26dc148ffb6c765"], [74, "GEO/GSE209635", "sc_87b8cb76a1467adad539"], [75, "GEO/GSE214088", "sc_264edd386fe70d789dca"], [76, "GEO/GSE217235", "sc_67f3a874a728a59ce28c"], [77, "GEO/GSE167363", "sc_5657fff6c3fdce8b167a"], [80, "GEO/GSE168191", "sc_6462519944afe15b475c"], [82, "ArrayExpress/E-MTAB-8322", "sc_3588b3f2cff1ef587357"], [88, "GEO/GSE202379", "sc_1831ffa1cc03c05bd065"], [90, "GEO/GSE207633", "sc_789bfcecdd5784bcf130"], [92, "GEO/GSE277276", "sc_ca29448245b072b35cb8"], [99, "GEO/GSE335789", "sc_737ed1fe64074b3954c4"], [118, "GEO/GSE335977", "sc_e25f604f0c1360dbb115"], [125, "GEO/GSE268626", "sc_45c3ab713fb001d3409e"], [129, "GEO/GSE345981", "sc_d94984b67018fcb46d1c"], [145, "GEO/GSE342074", "sc_9e643a5ed93649f284f6"], [173, "GEO/GSE213849", "sc_a18fe0a57cde5d609ca1"], [179, "GEO/GSE249793", "sc_0cd4c1db9cd14993cb51"], [228, "GEO/GSE231794", "sc_9e4e6248e1fa05f376a2"], [232, "GEO/GSE315728", "sc_f348358f12fa4d6a884a"], [233, "GEO/GSE279570", "sc_e36c8936469a34762cdc"], [234, "GEO/GSE229173", "sc_91b8b75a2c19996e4546"], [236, "GEO/GSE169136", "sc_ce04ef37f52667c82759"], [248, "GEO/GSE228421", "sc_b1554bff4e3455312523"], [249, "GEO/GSE171213", "sc_665afe194153e3cff001"], [250, "GEO/GSE292979", "sc_86373dacfcaa4152bee1"], [253, "GEO/GSE175453", "sc_a8fef895a1ee82e492ed"], [254, "GEO/GSE296117", "sc_7d0e9a24d7db65726aa1"], [257, "HCA/5bd01deb-01ee-4611-8efd-cf0ec5f56ac4", "sc_101c4ce63c4e82c72605"], [259, "GEO/GSE267033", "sc_e56769b9f7fb903457d0"]], [[0, "8fbed3_lung_parenchyma__03.02", "COPD", "Study controls", "lung parenchyma", "Lung", "cell", false, "03.02", "COPD", "arm", "control"], [1, "b61a92_bronchus__03.02", "COPD", "Study controls", "bronchus", "Bronchus", "cell", false, "03.02", "COPD", "arm", "control"], [2, "a199ca_blood__01.07", "Juvenile dermatomyositis", "Study controls", "blood", "Blood", "cell", false, "01.07", "Dermatomyositis", "arm", "control"], [3, "cdabcf_blood__09.01", "Sepsis", "Study controls", "blood", "Blood", "cell", false, "09.01", "Sepsis", "arm", "control"], [4, "9fcb0b_gingiva__08.01", "Periodontitis", "Study controls", "gingiva", "Gingiva", "cell", false, "08.01", "Periodontitis", "arm", "control"], [5, "c46_9_0", "Post-COVID-19", "Non-COVID-19", "heart left ventricle", "Heart", "nucleus", false, "", "", "unspecified", "disease"], [6, "0e5c75_ileum__02.01", "Crohn disease", "Study controls", "ileum", "Ileum", "cell", false, "02.01", "Crohn disease", "arm", "control"], [6, "x010_004_CDstatus", "Crohn disease · inflamed", "Crohn disease · uninflamed", "blood", "Blood", "cell", false, "02.01", "Crohn disease", "arm", "activity"], [6, "x010_005_CDstatus", "Crohn disease · inflamed", "Crohn disease · uninflamed", "ileum", "Ileum", "cell", false, "02.01", "Crohn disease", "arm", "activity"], [7, "789ad8_blood__01.01", "Rheumatoid arthritis", "Study controls", "blood", "Blood", "cell", false, "01.01", "Rheumatoid arthritis", "arm", "control"], [7, "x011_007_ARI", "ACPA+ at risk", "Study controls", "blood", "Blood", "cell", false, "", "", "unspecified", "control"], [7, "x011_007_ERA", "ACPA+ early rheumatoid arthritis", "ACPA+ at risk", "blood", "Blood", "cell", false, "01.01", "Rheumatoid arthritis", "arm", "disease"], [8, "x012_011_dx0201", "Crohn disease", "Study controls", "mucosa of sigmoid colon", "Colon", "cell", false, "02.01", "Crohn disease", "arm", "control"], [8, "x012_011_dx0202", "Ulcerative colitis", "Study controls", "mucosa of sigmoid colon", "Colon", "cell", false, "02.02", "Ulcerative colitis", "arm", "control"], [9, "b0ef44_skin__06.02", "Atopic dermatitis", "Healthy controls", "skin of body", "Skin", "cell", false, "06.02", "Atopic dermatitis", "arm", "control"], [10, "df1edb_labial_gland__01.04", "Sjögren disease", "Study controls", "labial gland", "Salivary", "cell", false, "01.04", "Sjögren syndrome", "arm", "control"], [11, "e365d9_blood__04.01", "Multiple sclerosis", "Study controls", "blood", "Blood", "cell", false, "04.01", "Multiple sclerosis", "arm", "control"], [12, "218acb_blood__01.02", "Systemic lupus erythematosus", "Study controls", "blood", "Blood", "cell", false, "01.02", "Systemic lupus erythematosus", "arm", "control"], [13, "5e9d99_ileum__02.01", "Crohn disease", "Study controls", "ileum", "Ileum", "cell", false, "02.01", "Crohn disease", "arm", "control"], [13, "x018_013_CDstatus", "Crohn disease · inflamed", "Crohn disease · uninflamed", "ileum", "Ileum", "cell", false, "02.01", "Crohn disease", "arm", "activity"], [14, "a37f85_ileum_lamina_propria__02.01", "Crohn disease", "Study controls", "ileum lamina propria", "Ileum", "cell", false, "02.01", "Crohn disease", "arm", "control"], [15, "0f4865_ileum_lamina_propria__02.01", "Crohn disease", "Study controls", "ileum lamina propria", "Ileum", "cell", false, "02.01", "Crohn disease", "arm", "control"], [16, "fe4b89_ileal_epithelium__02.01", "Crohn disease", "Study controls", "ileal epithelium", "Ileum", "cell", false, "02.01", "Crohn disease", "arm", "control"], [17, "37a17b_cortex__04.03", "Alzheimer disease", "Study controls", "dorsolateral prefrontal cortex", "Cortex", "nucleus", false, "04.03", "Alzheimer disease", "arm", "control"], [17, "37a17b_cortex__04.04", "Parkinson disease", "Study controls", "dorsolateral prefrontal cortex", "Cortex", "nucleus", false, "04.04", "Parkinson disease", "arm", "control"], [18, "5c97ee_cortex__05.01", "Atherosclerotic cardiovascular disease", "Study controls", "dorsolateral prefrontal cortex", "Cortex", "nucleus", false, "05.01", "Atherosclerosis", "arm", "control"], [19, "x027_014_dx0601", "Psoriasis", "Study controls", "skin of body", "Skin", "cell", false, "06.01", "Psoriasis", "arm", "control"], [20, "8e47ed_ileal_mucosa__02.01", "Crohn disease", "Study controls", "ileal mucosa", "Ileum", "cell", false, "02.01", "Crohn disease", "arm", "control"], [21, "x029_015_dx0206", "NASH", "Study controls", "liver", "Liver", "nucleus", false, "02.06", "Metabolic steatohepatitis", "arm", "control"], [22, "c46_30_0", "D28", "Base", "blood", "Blood", "cell", true, "01.02", "Systemic lupus erythematosus", "cohort", "followup"], [22, "c46_30_1", "M3", "Base", "blood", "Blood", "cell", true, "01.02", "Systemic lupus erythematosus", "cohort", "followup"], [23, "c46_31_0", "D28", "Base", "blood", "Blood", "cell", true, "01.02", "Systemic lupus erythematosus", "cohort", "followup"], [23, "c46_31_1", "M3", "Base", "blood", "Blood", "cell", true, "01.02", "Systemic lupus erythematosus", "cohort", "followup"], [24, "c46_32_1", "M3", "Base", "blood", "Blood", "cell", true, "01.02", "Systemic lupus erythematosus", "cohort", "followup"], [25, "c46_33_0", "pulmonary emphysema", "normal", "alveolus of lung", "Lung", "cell", false, "", "", "unspecified", "control"], [26, "c46_34_0", "pulmonary emphysema", "normal", "alveolus of lung", "Lung", "cell", false, "", "", "unspecified", "control"], [27, "d18736_blood__01.01", "Rheumatoid arthritis", "Study controls", "blood", "Blood", "cell", false, "01.01", "Rheumatoid arthritis", "arm", "control"], [28, "2dc198_lung__03.04", "Cystic fibrosis", "Healthy controls", "lung", "Lung", "cell", false, "03.04", "Cystic fibrosis", "arm", "control"], [29, "9f2226_lung__03.04", "Cystic fibrosis", "Study controls", "lung", "Lung", "cell", false, "03.04", "Cystic fibrosis", "arm", "control"], [29, "9f2226_nose__03.05", "Chronic rhinitis", "Study controls", "nose", "Nose", "cell", false, "03.05", "Rhinitis", "arm", "control"], [30, "x042_016_group0", "COPD", "Study controls", "lung", "Lung", "cell", false, "03.02", "COPD", "arm", "control"], [30, "x042_016_group1", "IPF", "Study controls", "lung", "Lung", "cell", false, "03.03", "Idiopathic pulmonary fibrosis", "arm", "control"], [30, "x042_016_subgroups", "IPF", "COPD", "lung", "Lung", "cell", false, "03.03", "Idiopathic pulmonary fibrosis", "arm", "disease"], [31, "x043_017_MS0", "chronic active MS lesion edge", "Control white matter", "brain", "Brain", "nucleus", false, "04.01", "Multiple sclerosis", "arm", "control"], [31, "x043_017_MS1", "chronic inactive MS lesion edge", "Control white matter", "brain", "Brain", "nucleus", false, "04.01", "Multiple sclerosis", "arm", "control"], [31, "x043_017_MS2", "MS periplaque white matter", "Control white matter", "brain", "White_matter", "nucleus", false, "04.01", "Multiple sclerosis", "arm", "control"], [32, "x044_019_dx0202", "Ulcerative colitis", "Study controls", "colon", "Colon", "cell", false, "02.02", "Ulcerative colitis", "arm", "control"], [32, "x044_020_dx0202", "Ulcerative colitis", "Study controls", "colonic epithelium", "Colon", "cell", false, "02.02", "Ulcerative colitis", "arm", "control"], [33, "x045_039_group0", "patients with emphysematous COPD", "Study controls", "lung", "Lung", "cell", false, "03.02", "COPD", "arm", "control"], [33, "x045_039_group1", "patients with nonemphysematous COPD", "Study controls", "lung", "Lung", "cell", false, "03.02", "COPD", "arm", "control"], [33, "x045_039_subgroups", "patients with nonemphysematous COPD", "patients with emphysematous COPD", "lung", "Lung", "cell", false, "03.02", "COPD", "arm", "activity"], [34, "x047_041_case", "RA-ILD patient", "Study controls", "lung", "Lung", "cell", false, "01.01", "Rheumatoid arthritis", "arm", "control"], [35, "x048_042_case", "Psoriasis", "Healthy controls", "skin", "Skin", "cell", false, "06.01", "Psoriasis", "arm", "control"], [36, "x049_043_case", "endometriosis", "Study controls", "endometrium", "Endometrium", "cell", false, "07.05", "Endometriosis", "arm", "control"], [36, "x049_044_case", "endometriosis", "Study controls", "endometrium", "Endometrium", "nucleus", false, "07.05", "Endometriosis", "arm", "control"], [37, "c46_50_0", "MS", "Ab-mediated IDD", "PBMC", "PBMC", "cell", false, "04.01", "Multiple sclerosis", "arm", "disease"], [37, "c46_50_1", "MS", "Ab-mediated IDD", "CSF", "CSF", "cell", false, "04.01", "Multiple sclerosis", "arm", "disease"], [38, "new51_ileum", "CD", "control", "ileum", "Ileum", "cell", false, "02.01", "Crohn disease", "arm", "control"], [38, "new51_colon", "CD", "control", "colon", "Colon", "cell", false, "02.01", "Crohn disease", "arm", "control"], [39, "x052_049_case", "Ulcerative colitis", "Healthy controls", "colon", "Colon", "cell", false, "02.02", "Ulcerative colitis", "arm", "control"], [40, "x054_051_case", "pediatric SLE donor", "Healthy controls", "PBMC", "PBMC", "cell", false, "01.02", "Systemic lupus erythematosus", "arm", "control"], [41, "x055_052_case", "MS", "Study controls", "brain", "Brain", "nucleus", false, "04.01", "Multiple sclerosis", "arm", "control"], [42, "x056_053_group0", "patient with PD without DM", "Healthy controls", "PBMC", "PBMC", "cell", false, "08.01", "Periodontitis", "arm", "control"], [42, "x056_053_group1", "patients with PDDM", "Healthy controls", "PBMC", "PBMC", "cell", false, "08.01", "Periodontitis", "arm", "control"], [42, "x056_053_subgroups", "patients with PDDM", "patient with PD without DM", "PBMC", "PBMC", "cell", false, "08.01", "Periodontitis", "arm", "activity"], [43, "new58_lung", "COPD", "Control", "lung", "Lung", "cell", false, "03.02", "COPD", "arm", "control"], [44, "x059_055_case", "SjD", "Healthy controls", "PBMC", "PBMC", "cell", false, "01.04", "Sjögren syndrome", "arm", "control"], [45, "x060_056_case", "Rheumatoid Arthritis", "Healthy controls", "blood", "Blood", "cell", false, "01.01", "Rheumatoid arthritis", "arm", "control"], [46, "c46_62_0", "individuals with ANCA-associated glomerulonephritis", "control", "kidney", "Kidney", "nucleus", false, "01.12", "ANCA-associated vasculitis", "arm", "control"], [47, "new63_synovium", "rheumatoid arthritis", "osteoarthritis", "synovium", "Synovium", "cell", false, "01.01", "Rheumatoid arthritis", "arm", "disease"], [48, "x064_061_case", "Endometriosis", "Study controls", "endometrium", "Endometrium", "cell", false, "07.05", "Endometriosis", "arm", "control"], [49, "x066_066_case", "Systemic sclerosis", "Study controls", "PBMC", "PBMC", "cell", false, "01.05", "Systemic sclerosis", "arm", "control"], [50, "x067_067_group0", "IPF", "Study controls", "lung", "Lung", "cell", false, "03.03", "Idiopathic pulmonary fibrosis", "arm", "control"], [50, "x067_067_group1", "SSc-ILD", "Study controls", "lung", "Lung", "cell", false, "01.05", "Systemic sclerosis", "arm", "control"], [50, "x067_067_subgroups", "SSc-ILD", "IPF", "lung", "Lung", "cell", false, "01.05", "Systemic sclerosis", "arm", "disease"], [51, "x068_068_TX02010", "Crohn disease post-treatment", "Crohn disease baseline", "Ascending Colon", "Colon", "cell", true, "02.01", "Crohn disease", "arm", "treatment"], [51, "x068_068_TX02011", "Crohn disease post-treatment", "Crohn disease baseline", "Descending Colon", "Colon", "cell", true, "02.01", "Crohn disease", "arm", "treatment"], [51, "x068_068_TX02012", "Crohn disease post-treatment", "Crohn disease baseline", "Rectum", "Rectum", "cell", true, "02.01", "Crohn disease", "arm", "treatment"], [51, "x068_068_TX02014", "Crohn disease post-treatment", "Crohn disease baseline", "Terminal Ileum", "Ileum", "cell", true, "02.01", "Crohn disease", "arm", "treatment"], [51, "x068_068_TX02021", "Ulcerative colitis post-treatment", "Ulcerative colitis baseline", "Descending Colon", "Colon", "cell", true, "02.02", "Ulcerative colitis", "arm", "treatment"], [51, "x068_068_TX02022", "Ulcerative colitis post-treatment", "Ulcerative colitis baseline", "Rectum", "Rectum", "cell", true, "02.02", "Ulcerative colitis", "arm", "treatment"], [51, "x068_068_TX02023", "Ulcerative colitis post-treatment", "Ulcerative colitis baseline", "Sigmoid", "Colon", "cell", true, "02.02", "Ulcerative colitis", "arm", "treatment"], [52, "x069_069_case", "Multiple sclerosis", "Healthy controls", "CSF", "CSF", "cell", false, "04.01", "Multiple sclerosis", "arm", "control"], [53, "x070_070_group0", "Progressive IPF", "Study controls", "PBMC", "PBMC", "cell", false, "03.03", "Idiopathic pulmonary fibrosis", "arm", "control"], [53, "x070_070_group1", "Stable IPF", "Study controls", "PBMC", "PBMC", "cell", false, "03.03", "Idiopathic pulmonary fibrosis", "arm", "control"], [53, "x070_070_subgroups", "Stable IPF", "Progressive IPF", "PBMC", "PBMC", "cell", false, "03.03", "Idiopathic pulmonary fibrosis", "arm", "activity"], [54, "c46_72_0", "Baseline · Lesional", "Baseline · Non-lesional", "skin", "Skin", "cell", true, "06.01", "Psoriasis", "cohort", "activity"], [54, "c46_72_1", "Lesional · Month 7 after risankizumab", "Lesional · Baseline", "skin", "Skin", "cell", true, "06.01", "Psoriasis", "cohort", "treatment"], [55, "c46_74_0", "PBO · Week 6", "PBO · Baseline", "skin", "Skin", "cell", true, "01.05", "Systemic sclerosis", "cohort", "followup"], [55, "c46_74_1", "TOFA · Week 6", "TOFA · Baseline", "skin", "Skin", "cell", true, "01.05", "Systemic sclerosis", "cohort", "treatment"], [56, "x075_075_case", "Systemic sclerosis", "Healthy controls", "skin", "Skin", "cell", false, "01.05", "Systemic sclerosis", "arm", "control"], [57, "new76_liver", "NASH", "NAFLD", "liver", "Liver", "cell", false, "02.06", "Metabolic steatohepatitis", "arm", "disease"], [58, "c46_77_0", "Sepsis · T6", "Sepsis · T0", "blood", "Blood", "cell", true, "09.01", "Sepsis", "arm", "followup"], [59, "c46_80_0", "COPD", "Healthy", "lung", "Lung", "cell", false, "03.02", "COPD", "arm", "control"], [60, "x082_085_group0", "rheumatoid arthritis", "Study controls", "synovial membrane", "Synovium", "cell", false, "01.01", "Rheumatoid arthritis", "arm", "control"], [60, "x082_085_group1", "undifferentiated arthritis", "Study controls", "synovial membrane", "Synovium", "cell", false, "", "", "unspecified", "control"], [60, "x082_085_subgroups", "undifferentiated arthritis", "rheumatoid arthritis", "synovial membrane", "Synovium", "cell", false, "", "", "unspecified", "disease"], [61, "x088_095_group0", "NASH w/o cirrhosis", "Healthy controls", "liver", "Liver", "nucleus", false, "02.06", "Metabolic steatohepatitis", "arm", "control"], [61, "x088_095_group1", "NASH with cirrhosis", "Healthy controls", "liver", "Liver", "nucleus", false, "02.06", "Metabolic steatohepatitis", "arm", "control"], [61, "x088_095_subgroups", "NASH with cirrhosis", "NASH w/o cirrhosis", "liver", "Liver", "nucleus", false, "02.06", "Metabolic steatohepatitis", "arm", "activity"], [62, "new90_pbmc", "Active SJIA", "Inactive SJIA", "PBMC", "PBMC", "cell", false, "01.11", "Still disease", "arm", "activity"], [63, "new92_duodenum", "Coeliac", "control", "duodenum", "Duodenum", "cell", false, "02.09", "Celiac disease", "arm", "control"], [64, "c46_99_0", "Atherosclerosis", "Healthy", "PBMC", "PBMC", "cell", false, "05.01", "Atherosclerosis", "arm", "control"], [65, "c46_118_0", "psoriasis", "healthy control", "blood", "Blood", "cell", false, "06.01", "Psoriasis", "arm", "control"], [66, "c46_125_0", "Crohn's Disease", "Healthy Control", "blood", "Blood", "cell", false, "02.01", "Crohn disease", "arm", "control"], [66, "c46_125_1", "Ulcerative Colitis", "Healthy Control", "blood", "Blood", "cell", false, "02.02", "Ulcerative colitis", "arm", "control"], [66, "c46_125_2", "Ulcerative Colitis", "Crohn's Disease", "blood", "Blood", "cell", false, "02.02", "Ulcerative colitis", "arm", "disease"], [67, "c46_129_0", "primary progressive multiple sclerosis", "healthy control", "PBMC", "PBMC", "cell", false, "04.01", "Multiple sclerosis", "arm", "control"], [67, "c46_129_1", "relapsing-remitting multiple sclerosis", "healthy control", "PBMC", "PBMC", "cell", false, "04.01", "Multiple sclerosis", "arm", "control"], [67, "c46_129_2", "relapsing-remitting multiple sclerosis", "primary progressive multiple sclerosis", "PBMC", "PBMC", "cell", false, "04.01", "Multiple sclerosis", "arm", "activity"], [68, "c46_145_0", "Sepsis", "Healthy control", "PBMC", "PBMC", "cell", false, "09.01", "Sepsis", "arm", "control"], [69, "c46_173_0", "Atopic dermatitis", "Healthy control", "skin", "Skin", "cell", false, "06.02", "Atopic dermatitis", "arm", "control"], [69, "c46_173_1", "Prurigo nodularis", "Healthy control", "skin", "Skin", "cell", false, "", "", "unspecified", "control"], [69, "c46_173_2", "Prurigo nodularis", "Atopic dermatitis", "skin", "Skin", "cell", false, "", "", "unspecified", "disease"], [70, "c46_179_0", "Hidradenitis suppurativa", "Healthy donor", "blood", "Blood", "cell", false, "06.06", "Hidradenitis suppurativa", "arm", "control"], [70, "c46_179_1", "Hidradenitis suppurativa", "Healthy donor", "skin", "Skin", "cell", false, "06.06", "Hidradenitis suppurativa", "arm", "control"], [71, "c46_228_0", "progressive non-segmental vitiligo", "healthy control", "PBMC", "PBMC", "cell", false, "06.03", "Vitiligo", "arm", "control"], [72, "c46_232_0", "Multiple sclerosis", "Healthy control", "ileum", "Ileum", "cell", false, "04.01", "Multiple sclerosis", "arm", "control"], [73, "c46_233_0", "COPD", "Study control", "lung", "Lung", "cell", false, "03.02", "COPD", "arm", "control"], [74, "c46_234_0", "septic shock secondary to acute cholangitis", "acute cholangitis", "PBMC", "PBMC", "cell", false, "09.01", "Sepsis", "arm", "disease"], [75, "c46_236_0", "inflamed", "non-inflamed", "colon", "Colon", "cell", true, "", "", "unspecified", "activity"], [76, "c46_248_0", "Baseline · Lesional", "Baseline · Non-lesional", "skin", "Skin", "cell", true, "06.01", "Psoriasis", "cohort", "activity"], [76, "c46_248_1", "Lesional · Day 14", "Lesional · Baseline", "skin", "Skin", "cell", true, "06.01", "Psoriasis", "cohort", "treatment"], [76, "c46_248_2", "Lesional · Day 3", "Lesional · Baseline", "skin", "Skin", "cell", true, "06.01", "Psoriasis", "cohort", "treatment"], [77, "x249_099_dx0801", "Periodontitis", "Healthy controls", "periodontal tissue", "Periodontium", "cell", false, "08.01", "Periodontitis", "arm", "control"], [78, "x250_100_dx0105", "Systemic sclerosis", "Healthy controls", "skin", "Skin", "cell", false, "01.05", "Systemic sclerosis", "arm", "control"], [79, "x253_102_dx0901", "Sepsis", "Healthy controls", "blood", "Blood", "cell", false, "09.01", "Sepsis", "arm", "control"], [80, "c46_254_0", "Adalimumab · post", "Adalimumab · baseline", "synovial fluid", "Synovial_fluid", "cell", true, "01.01", "Rheumatoid arthritis", "cohort", "treatment"], [81, "x257_105_dx0601", "Psoriasis", "Healthy controls", "skin", "Skin", "cell", false, "06.01", "Psoriasis", "arm", "control"], [81, "x257_105_dx0602", "Atopic dermatitis", "Healthy controls", "skin", "Skin", "cell", false, "06.02", "Atopic dermatitis", "arm", "control"], [82, "267033_blood__02.06", "MASLD / MASH", "Study controls", "white blood cells", "Leukocytes", "cell", false, "", "", "unspecified", "control"]], [["Total", "all", "All named profiles"], ["Epithelial", "class", "Epithelial cells"], ["MonoMac", "class", "Monocytes / macrophages"], ["T", "class", "T cells"], ["Fibroblast", "class", "Fibroblasts"], ["NK", "class", "Natural killer cells"], ["Endothelial", "class", "Endothelial cells"], ["Mural", "class", "Mural cells"], ["B", "class", "B cells"], ["T.07_T.10", "subtype", "FGFBP2+ cytotoxic CD8 T cells"], ["T.03_T.06", "subtype", "LEF1+ naive-like T cells"], ["MonoMac.10_MonoMac.12", "subtype", "PPARG+ alveolar macrophages"], ["Fibroblast.15", "subtype", "NPNT+ alveolar fibroblasts"], ["T.09", "subtype", "FOXP3+ regulatory CD4 T cells"], ["Epithelial.17", "subtype", "SFTPB+ type 2 alveolar cells"], ["MonoMac.02_MonoMac.14", "subtype", "FABP4+ alveolar macrophages"], ["Epithelial.08_Epithelial.26", "subtype", "RSPH1+ ciliated cells"], ["Epithelial.04_Epithelial.23", "subtype", "SFTPC+ type 2 alveolar cells"], ["MonoMac.01_MonoMac.08", "subtype", "VCAN+ classical monocytes"], ["Epithelial.01", "subtype", "MUC5AC+ goblet cells"], ["Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10", "subtype", "PI16+ adventitial-like fibroblasts"], ["T.01", "subtype", "CCR6+ memory-like CD4 T cells"], ["T.08", "subtype", "TRDC+ gamma delta T cells"], ["B.01_B.04_B.13", "subtype", "IGHD+ naive-like B cells"], ["T.02", "subtype", "CCR7+ naive-like T cells"], ["Plasma", "class", "Plasma cells / plasmablasts"], ["DC", "class", "Dendritic cells"], ["NK.01_NK.06_NK.07_NK.09_NK.12", "subtype", "FCGR3A+ cytotoxic NK cells"], ["T.05", "subtype", "GZMK+ effector memory-like CD8 T cells"], ["T.04", "subtype", "LTB+ memory-like CD4 T cells"], ["MonoMac.11", "subtype", "FCN1+ classical monocytes"], ["MonoMac.05", "subtype", "C1QA+ complement-rich macrophages"], ["MonoMac.06", "subtype", "CDKN1C+ nonclassical monocytes"], ["B.02_B.05", "subtype", "AIM2+ memory-like B cells"], ["MonoMac.07", "subtype", "IFIT1+ interferon-high classical monocytes"], ["NK.05", "subtype", "GZMB+ cytotoxic NK cells"], ["T.15", "subtype", "MKI67+ cycling cytotoxic CD8 T cells"], ["B.01_B.04", "subtype", "IGHD+ naive-like B cells"], ["T.12", "subtype", "GZMH+ cytotoxic T cells"], ["NK.08", "subtype", "XCL1+ CD56-bright-like NK cells"], ["Plasma.07", "subtype", "MKI67+ cycling plasmablasts"], ["T.13", "subtype", "SLC4A10+ MAIT-like cells"], ["T.14", "subtype", "IFIT1+ interferon-high naive-like T cells"], ["B.10", "subtype", "TCL1A+ naive-like B cells"], ["Mast", "class", "Mast cells"], ["Endothelial.02", "subtype", "CA4+ capillary endothelial cells"], ["Mural.01_Mural.13", "subtype", "KCNJ8+ pericytes"], ["Endothelial.08", "subtype", "GJA5+ arterial endothelial cells"], ["Mast.01", "subtype", "CTSG+ mast cells"], ["Plasma.03_Plasma.10", "subtype", "IGHG2+ IgG plasma cells"], ["Plasma.08_Plasma.09", "subtype", "IGHG3+ IgG plasma cells"], ["DC.01_DC.04", "subtype", "CLEC10A+ type 2 conventional dendritic cells"], ["MonoMac.03", "subtype", "FOLR2+ perivascular-like macrophages"], ["DC.02_DC.05", "subtype", "CCR7+ migratory dendritic cells"], ["Cardiomyocyte", "class", "Cardiomyocytes"], ["Glia", "class", "Other glia"], ["Mural.09_Mural.12_Mural.14", "subtype", "ABCC9+ pericytes"], ["Endothelial.02_Endothelial.15", "subtype", "CA4+ capillary endothelial cells"], ["Fibroblast.22", "subtype", "DPT+ adventitial-like fibroblasts"], ["MonoMac.13_MonoMac.17", "subtype", "LYVE1+ perivascular-like macrophages"], ["Cardiomyocyte.03", "subtype", "NPPA+ atrial-like cardiomyocytes"], ["Mural.06_Mural.07", "subtype", "MYH11+ smooth muscle cells"], ["Glia.02", "subtype", "NCAM1+ nonmyelinating Schwann-like cells"], ["Endothelial.09_Endothelial.20", "subtype", "SELP+ venous endothelial cells"], ["Fibroblast.18", "subtype", "CXCL1+ inflammatory fibroblasts"], ["ILC", "class", "Innate lymphoid cells"], ["Epithelial.10", "subtype", "MUC2+ intestinal goblet cells"], ["Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13", "subtype", "IGHA2+ IgA plasma cells"], ["Epithelial.11", "subtype", "FABP2+ absorptive enterocytes"], ["MonoMac.13", "subtype", "LYVE1+ perivascular-like macrophages"], ["Epithelial.30", "subtype", "POU2F3+ tuft cells"], ["Fibroblast.05_Fibroblast.11", "subtype", "WNT2B+ intestinal niche fibroblasts"], ["MonoMac.04_MonoMac.15", "subtype", "CXCL8+ inflammatory monocytes"], ["B.06", "subtype", "FCER2+ naive-like B cells"], ["ILC.02", "subtype", "NCR2+ group 3 innate lymphoid cells"], ["Basophil", "class", "Basophils"], ["Basophil.02", "subtype", "HDC+ basophils"], ["DC.08", "subtype", "GZMB+ plasmacytoid dendritic cells"], ["NK.14", "subtype", "NCAM1+ CD56-bright-like NK cells"], ["Basophil.01", "subtype", "MS4A2+ basophils"], ["Platelet", "class", "Platelets / megakaryocytes"], ["DC.01", "subtype", "CLEC10A+ type 2 conventional dendritic cells"], ["B.11", "subtype", "IFIT3+ interferon-high naive-like B cells"], ["Platelet.01", "subtype", "PPBP+ platelets"], ["Erythroid", "class", "Erythroid cells"], ["HSPC", "class", "Blood progenitors"], ["Platelet.03", "subtype", "GATA1+ megakaryocytes"], ["NK.04_NK.11_NK.16", "subtype", "FGFBP2+ cytotoxic NK cells"], ["HSPC.02", "subtype", "MLLT3+ primitive hematopoietic progenitors"], ["Erythroid.01", "subtype", "TFRC+ erythroblasts"], ["Epithelial.09", "subtype", "TPH1+ enterochromaffin cells"], ["Melanocyte", "class", "Melanocytes"], ["Endothelial.07", "subtype", "CCL21+ lymphatic endothelial cells"], ["Epithelial.03", "subtype", "KRT6A+ keratin-rich reactive epithelial cells"], ["Epithelial.14", "subtype", "MKI67+ cycling keratin-rich reactive epithelial cells"], ["Mural.02_Mural.06", "subtype", "MYH11+ smooth muscle cells"], ["Epithelial.02", "subtype", "KRT1+ spinous keratinocytes"], ["Melanocyte.01_Melanocyte.02_Melanocyte.03", "subtype", "DCT+ pigment-producing melanocytes"], ["Mural.03", "subtype", "IFIT3+ interferon-high pericytes"], ["Epithelial.19", "subtype", "STATH+ serous acinar cells"], ["Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13_Plasma.14", "subtype", "IGHA2+ IgA plasma cells"], ["Mural.02_Mural.06_Mural.07", "subtype", "MYH11+ smooth muscle cells"], ["Endothelial.04", "subtype", "ACKR1+ venous endothelial cells"], ["B.08", "subtype", "TBX21+ atypical B cells"], ["OPC", "class", "Oligodendrocyte precursors"], ["Neuron", "class", "Neurons"], ["Oligodendrocyte", "class", "Oligodendrocytes"], ["Astrocyte", "class", "Astrocytes"], ["Microglia", "class", "Microglia"], ["OPC.01_OPC.02_OPC.03_OPC.04", "subtype", "VCAN+ oligodendrocyte precursors"], ["Neuron.01_Neuron.02_Neuron.07_Neuron.12", "subtype", "LINC00507+ upper-layer excitatory neurons"], ["Neuron.03", "subtype", "VIP+ interneurons"], ["Neuron.06_Neuron.08", "subtype", "FOXP2+ deep-layer excitatory neurons"], ["Neuron.05_Neuron.14", "subtype", "PVALB+ parvalbumin interneurons"], ["Oligodendrocyte.04", "subtype", "ENPP6+ immature oligodendrocytes"], ["Neuron.10_Neuron.16_Neuron.19", "subtype", "LAMP5+ interneurons"], ["Neuron.04", "subtype", "SST+ somatostatin interneurons"], ["Microglia.01_Microglia.02", "subtype", "P2RY12+ homeostatic-like microglia"], ["Neuron.13_Neuron.15_Neuron.18", "subtype", "FEZF2+ deep-layer excitatory neurons"], ["Astrocyte.02", "subtype", "GFAP+ reactive-like astrocytes"], ["Oligodendrocyte.02", "subtype", "MOBP+ myelin-rich oligodendrocytes"], ["Neuron.09", "subtype", "RELN+ LAMP5 interneurons"], ["Neuron.11", "subtype", "CUX2+ upper-layer excitatory neurons"], ["Astrocyte.04_Astrocyte.08", "subtype", "SERPINA3+ reactive-like astrocytes"], ["Endothelial.12", "subtype", "SLC2A1+ brain endothelial cells"], ["Mural.09_Mural.12", "subtype", "ABCC9+ pericytes"], ["Neuron.17", "subtype", "TBR1+ deep-layer excitatory neurons"], ["Astrocyte.01", "subtype", "SLC1A3+ transporter-rich astrocytes"], ["Oligodendrocyte.05", "subtype", "MAG+ myelin-rich oligodendrocytes"], ["Microglia.05", "subtype", "HLA-DPA1+ MHC class II-rich microglia"], ["Mural.09", "subtype", "ABCC9+ pericytes"], ["Plasma.01_Plasma.02_Plasma.06_Plasma.13", "subtype", "IGHA2+ IgA plasma cells"], ["Hepatocyte", "class", "Hepatocytes"], ["Neutrophil", "class", "Neutrophils"], ["Neutrophil.05_Neutrophil.06", "subtype", "BPI+ immature neutrophils"], ["Neutrophil.01_Neutrophil.03", "subtype", "FCGR3B+ mature neutrophils"], ["Neutrophil.02", "subtype", "IFIT1+ interferon-high mature neutrophils"], ["Mural.05_Mural.10", "subtype", "ACTG2+ smooth muscle cells"], ["Fibroblast.12", "subtype", "HLA-DRA+ MHC class II-rich fibroblasts"], ["Endothelial.09", "subtype", "SELP+ venous endothelial cells"], ["B.03_B.16", "subtype", "CD83+ activated B cells"], ["MonoMac.09", "subtype", "IL1B+ inflammatory monocytes"], ["Mast.03", "subtype", "TPSG1+ tryptase-rich mast cells"], ["NK.05_NK.17_NK.18", "subtype", "GZMB+ cytotoxic NK cells"], ["Epithelial.25", "subtype", "CAV1+ type 1 alveolar cells"], ["Plasma.02_Plasma.04", "subtype", "IGHA2+ IgA plasma cells"], ["MonoMac.16", "subtype", "TOP2A+ cycling alveolar macrophages"], ["Mesothelial", "class", "Mesothelial cells"], ["Mesothelial.02", "subtype", "UPK3B+ mesothelial cells"], ["OPC.02_OPC.03_OPC.04", "subtype", "VCAN+ oligodendrocyte precursors"], ["NK.02_NK.10", "subtype", "CXCR6+ resident-like NK cells"], ["DC.03", "subtype", "CADM1+ type 1 conventional dendritic cells"], ["NK.04_NK.11", "subtype", "FGFBP2+ cytotoxic NK cells"], ["B.05", "subtype", "AIM2+ memory-like B cells"], ["Fibroblast.03", "subtype", "IL6+ inflammatory fibroblasts"], ["Fibroblast.04", "subtype", "LEFTY2+ decidual-like stromal cells"], ["Epithelial.16", "subtype", "SCGB2A1+ endometrial secretory cells"], ["Mural.01", "subtype", "KCNJ8+ pericytes"], ["Fibroblast.09", "subtype", "IGFBP1+ decidual-like stromal cells"], ["Epithelial.22", "subtype", "PAEP+ endometrial secretory cells"], ["Fibroblast.19", "subtype", "TOP2A+ cycling matrix-rich fibroblasts"], ["Neutrophil.01", "subtype", "FCGR3B+ mature neutrophils"], ["Plasma.01_Plasma.02_Plasma.06_Plasma.13_Plasma.14", "subtype", "IGHA2+ IgA plasma cells"], ["Plasma.05_Plasma.11", "subtype", "IGHM+ IgM plasma cells"], ["MonoMac.04", "subtype", "CXCL8+ inflammatory monocytes"], ["NK.05_NK.18", "subtype", "GZMB+ cytotoxic NK cells"], ["Epithelial.12", "subtype", "SLC34A1+ proximal tubule cells"], ["Epithelial.07", "subtype", "KCNJ1+ thick ascending limb cells"], ["Plasma.01_Plasma.02_Plasma.04_Plasma.06", "subtype", "IGHA2+ IgA plasma cells"], ["Fibroblast.14_Fibroblast.23", "subtype", "PRG4+ lining-like synovial fibroblasts"], ["Epithelial.20", "subtype", "KRT16+ keratin-rich reactive epithelial cells"], ["Endothelial.18", "subtype", "SOSTDC1+ aerocyte capillary cells"], ["Fibroblast.01_Fibroblast.02_Fibroblast.06", "subtype", "PI16+ adventitial-like fibroblasts"], ["Hepatocyte.01_Hepatocyte.10", "subtype", "FASN+ lipid metabolism-rich hepatocytes"], ["Endothelial.13", "subtype", "STAB2+ sinusoidal endothelial cells"], ["MonoMac.01", "subtype", "VCAN+ classical monocytes"], ["T.07", "subtype", "FGFBP2+ cytotoxic CD8 T cells"], ["NK.01_NK.07_NK.09_NK.12", "subtype", "FCGR3A+ cytotoxic NK cells"], ["NK.04_NK.16", "subtype", "FGFBP2+ cytotoxic NK cells"], ["NK.05_NK.17", "subtype", "GZMB+ cytotoxic NK cells"], ["Neutrophil.05", "subtype", "BPI+ immature neutrophils"], ["B.01", "subtype", "IGHD+ naive-like B cells"], ["T.03", "subtype", "LEF1+ naive-like T cells"], ["Neutrophil.04", "subtype", "CXCR2+ mature neutrophils"], ["B.15", "subtype", "ITGAX+ atypical B cells"], ["Epithelial.18", "subtype", "SI+ absorptive enterocytes"], ["Epithelial.08", "subtype", "RSPH1+ ciliated cells"], ["ILC.01", "subtype", "IL22+ group 3 innate lymphoid cells"], ["Melanocyte.01_Melanocyte.02", "subtype", "DCT+ pigment-producing melanocytes"], ["B.03", "subtype", "CD83+ activated B cells"], ["Fibroblast.03_Fibroblast.21", "subtype", "IL6+ inflammatory fibroblasts"], ["NK.01_NK.07_NK.12", "subtype", "FCGR3A+ cytotoxic NK cells"]], [[0, 0, 9, 7, 38936, 18561], [0, 1, 9, 7, 5118, 14097], [0, 2, 9, 7, 9678, 14486], [0, 3, 9, 7, 16435, 12716], [0, 4, 8, 7, 2304, 8248], [0, 5, 8, 6, 1038, 3371], [0, 6, 8, 5, 675, 5793], [0, 7, 8, 5, 1166, 5058], [0, 8, 6, 5, 652, 5490], [0, 9, 9, 7, 2494, 7929], [0, 10, 8, 7, 10571, 11519], [0, 11, 8, 7, 6346, 13531], [0, 12, 7, 7, 1663, 7345], [0, 13, 7, 6, 914, 4378], [0, 14, 6, 7, 1856, 9147], [0, 15, 6, 5, 1228, 9097], [0, 16, 6, 5, 1085, 10969], [0, 17, 6, 5, 1141, 7502], [0, 18, 6, 5, 1042, 8263], [1, 0, 5, 12, 56650, 17461], [1, 1, 5, 12, 22911, 15344], [1, 4, 5, 12, 5714, 10985], [1, 2, 5, 12, 6526, 9842], [1, 7, 5, 12, 3313, 9927], [1, 6, 5, 11, 2083, 8389], [1, 3, 5, 10, 9617, 8253], [1, 19, 5, 12, 6093, 11695], [1, 16, 5, 12, 12450, 13677], [1, 12, 5, 10, 2365, 8751], [1, 20, 5, 10, 1390, 4929], [1, 21, 5, 9, 5700, 6198], [1, 22, 5, 8, 679, 1266], [2, 0, 15, 5, 22349, 11200], [2, 8, 15, 5, 3508, 6309], [2, 3, 15, 5, 14165, 9694], [2, 2, 14, 5, 2996, 6839], [2, 5, 11, 5, 1442, 3390], [2, 23, 14, 5, 1463, 2741], [2, 10, 13, 5, 5736, 7824], [2, 24, 11, 5, 3438, 5533], [2, 9, 9, 5, 801, 2127], [2, 18, 9, 5, 1579, 4744], [3, 0, 23, 10, 239704, 14177], [3, 2, 23, 10, 88688, 11540], [3, 5, 23, 10, 20490, 7999], [3, 3, 23, 10, 113683, 12239], [3, 8, 21, 10, 10734, 7605], [3, 25, 16, 9, 2153, 5072], [3, 26, 12, 10, 2499, 4733], [3, 27, 23, 10, 16498, 7568], [3, 28, 23, 10, 6488, 5476], [3, 29, 23, 10, 21630, 9163], [3, 24, 22, 10, 32306, 9088], [3, 9, 22, 10, 21413, 8421], [3, 10, 22, 10, 19864, 8994], [3, 18, 22, 10, 53118, 10631], [3, 30, 21, 10, 4191, 7107], [3, 13, 21, 10, 2909, 4285], [3, 31, 20, 10, 8008, 2538], [3, 32, 19, 10, 12460, 8621], [3, 33, 16, 10, 4271, 5465], [3, 34, 14, 10, 9742, 5770], [3, 35, 13, 10, 1695, 1164], [3, 36, 16, 7, 1572, 6162], [3, 37, 13, 9, 3524, 3964], [3, 38, 11, 10, 811, 2115], [3, 39, 10, 10, 1176, 2226], [3, 40, 13, 5, 1445, 5836], [3, 41, 8, 10, 2658, 4264], [3, 42, 7, 8, 3206, 3396], [3, 43, 5, 7, 530, 1374], [4, 0, 10, 15, 61897, 13916], [4, 3, 10, 15, 13182, 5594], [4, 2, 9, 15, 3385, 3864], [4, 7, 9, 15, 4749, 5201], [4, 26, 9, 14, 2369, 3305], [4, 6, 9, 14, 11283, 10526], [4, 1, 8, 15, 4352, 7241], [4, 44, 9, 14, 3092, 2150], [4, 25, 10, 11, 9500, 1040], [4, 4, 6, 14, 5462, 5684], [4, 8, 9, 7, 2724, 2042], [4, 5, 6, 8, 838, 866], [4, 45, 8, 14, 2267, 6287], [4, 21, 8, 14, 3059, 1748], [4, 46, 9, 13, 2269, 3744], [4, 47, 7, 14, 2699, 6848], [4, 28, 7, 14, 3692, 2106], [4, 48, 7, 13, 2107, 1170], [4, 49, 9, 10, 5671, 631], [4, 31, 8, 9, 1041, 960], [4, 22, 6, 10, 710, 1145], [4, 13, 7, 8, 859, 1296], [4, 50, 9, 6, 2679, 732], [4, 51, 5, 9, 743, 2471], [4, 52, 6, 7, 635, 2038], [4, 53, 5, 7, 472, 725], [5, 0, 10, 8, 31545, 14976], [5, 6, 10, 8, 8280, 8707], [5, 4, 10, 8, 7167, 10319], [5, 2, 10, 8, 4238, 5537], [5, 7, 10, 8, 5367, 7004], [5, 54, 8, 8, 4347, 10325], [5, 3, 9, 7, 1360, 1601], [5, 55, 8, 3, 563, 2839], [5, 56, 10, 8, 4543, 6225], [5, 57, 10, 8, 6088, 7226], [5, 58, 10, 8, 6346, 10153], [5, 59, 10, 6, 2928, 5905], [5, 60, 8, 8, 4347, 10325], [5, 9, 8, 5, 661, 842], [5, 61, 9, 4, 755, 2561], [5, 62, 8, 3, 563, 2839], [5, 63, 6, 5, 1916, 5795], [5, 64, 6, 4, 376, 374], [5, 18, 7, 3, 907, 2431], [6, 0, 82, 207, 487449, 17063], [6, 3, 82, 205, 165304, 11462], [6, 1, 77, 197, 124459, 14259], [6, 25, 80, 180, 67009, 10870], [6, 2, 82, 174, 39466, 8146], [6, 8, 58, 148, 78176, 10355], [6, 4, 34, 33, 3756, 5774], [6, 65, 17, 5, 602, 4437], [6, 44, 12, 8, 875, 602], [6, 10, 80, 203, 127645, 11115], [6, 66, 77, 189, 79724, 12797], [6, 67, 80, 167, 54962, 9634], [6, 68, 64, 168, 34592, 11323], [6, 31, 69, 128, 18221, 1742], [6, 33, 50, 140, 44803, 9684], [6, 23, 44, 123, 30195, 7755], [6, 69, 66, 73, 8552, 8467], [6, 13, 63, 56, 8318, 4896], [6, 9, 52, 64, 6287, 3675], [6, 70, 37, 63, 3813, 7228], [6, 22, 27, 70, 6242, 4071], [6, 40, 22, 62, 8490, 9317], [6, 21, 24, 48, 3803, 3267], [6, 14, 27, 27, 1715, 8029], [6, 24, 18, 34, 2932, 1506], [6, 71, 28, 24, 2536, 5629], [6, 18, 25, 9, 2445, 6931], [6, 72, 27, 6, 5199, 2839], [6, 73, 5, 15, 951, 1800], [6, 29, 10, 9, 978, 1559], [6, 48, 11, 7, 797, 534], [6, 74, 12, 5, 452, 4240], [6, 28, 5, 10, 662, 1779], [7, 0, 51, 43, 448533, 16730], [7, 2, 51, 43, 109419, 13233], [7, 3, 51, 43, 288995, 14845], [7, 8, 50, 41, 31718, 10598], [7, 75, 46, 36, 6479, 3385], [7, 5, 42, 35, 6353, 6150], [7, 26, 39, 32, 3262, 8075], [7, 25, 8, 4, 432, 7600], [7, 9, 51, 43, 79053, 11811], [7, 10, 51, 43, 170354, 13912], [7, 18, 51, 43, 105018, 13225], [7, 13, 46, 41, 6705, 6773], [7, 33, 45, 41, 9144, 8201], [7, 23, 49, 37, 21735, 9400], [7, 29, 41, 36, 15412, 8070], [7, 76, 43, 30, 4098, 2563], [7, 77, 36, 28, 2783, 8080], [7, 24, 33, 29, 10759, 4750], [7, 78, 27, 27, 2390, 5478], [7, 28, 24, 20, 2659, 3675], [7, 79, 20, 20, 1961, 2336], [7, 32, 23, 16, 1880, 4839], [7, 27, 18, 10, 1907, 3555], [7, 41, 13, 13, 1592, 3535], [7, 72, 11, 10, 1411, 1424], [7, 40, 5, 4, 315, 7504], [8, 0, 40, 42, 223680, 17477], [8, 2, 40, 42, 23497, 9744], [8, 3, 40, 42, 79396, 12246], [8, 25, 40, 40, 40272, 11540], [8, 1, 37, 40, 46754, 14435], [8, 8, 31, 27, 26869, 9765], [8, 4, 14, 20, 2358, 6609], [8, 65, 9, 8, 481, 4011], [8, 44, 5, 7, 611, 704], [8, 67, 40, 40, 35222, 10967], [8, 10, 39, 41, 62497, 11860], [8, 66, 37, 40, 28729, 12904], [8, 31, 34, 35, 9221, 2674], [8, 69, 33, 33, 5132, 9087], [8, 68, 26, 38, 14477, 11886], [8, 13, 34, 29, 6063, 6022], [8, 9, 28, 24, 3660, 4572], [8, 33, 26, 24, 14981, 9223], [8, 23, 26, 18, 10956, 7363], [8, 70, 13, 24, 1541, 7818], [8, 71, 10, 18, 1623, 6509], [8, 72, 21, 6, 4831, 2980], [8, 14, 9, 18, 879, 8774], [8, 22, 11, 16, 1408, 3485], [8, 18, 16, 9, 2043, 7085], [8, 21, 9, 15, 1472, 3370], [8, 40, 10, 12, 2620, 8796], [8, 24, 7, 11, 1069, 2206], [8, 74, 7, 5, 334, 4196], [8, 48, 4, 7, 557, 616], [8, 29, 4, 6, 666, 2076], [8, 50, 4, 3, 640, 6007], [9, 0, 11, 26, 478310, 15682], [9, 8, 11, 26, 44653, 10828], [9, 26, 11, 26, 5042, 9104], [9, 2, 11, 26, 86914, 12211], [9, 5, 11, 26, 44280, 10970], [9, 3, 11, 26, 294064, 13970], [9, 80, 9, 16, 1694, 862], [9, 33, 11, 26, 12247, 9006], [9, 24, 11, 26, 55836, 10570], [9, 32, 11, 26, 15438, 9929], [9, 27, 11, 26, 35672, 10587], [9, 9, 11, 26, 32728, 9447], [9, 13, 11, 26, 8986, 7943], [9, 28, 11, 26, 18404, 9266], [9, 42, 11, 26, 8641, 4298], [9, 37, 11, 26, 26860, 9761], [9, 10, 11, 26, 85177, 11837], [9, 29, 11, 26, 69733, 11687], [9, 41, 11, 25, 12846, 8042], [9, 18, 11, 25, 53255, 11426], [9, 39, 10, 26, 4853, 7482], [9, 81, 10, 25, 3302, 8036], [9, 34, 11, 24, 16225, 9109], [9, 77, 8, 18, 1320, 5786], [9, 72, 8, 17, 968, 5059], [9, 73, 8, 13, 1949, 2543], [9, 35, 7, 14, 2146, 2087], [9, 82, 6, 9, 2869, 2446], [9, 83, 5, 9, 628, 452], [10, 0, 22, 26, 1023193, 15382], [10, 8, 22, 26, 93527, 10739], [10, 26, 22, 26, 10776, 9260], [10, 2, 22, 26, 180955, 12090], [10, 5, 22, 26, 88149, 10731], [10, 3, 22, 26, 643619, 13784], [10, 80, 18, 16, 2384, 817], [10, 25, 11, 6, 791, 5305], [10, 84, 9, 4, 1027, 2127], [10, 85, 8, 4, 534, 5215], [10, 33, 22, 26, 23140, 8817], [10, 24, 22, 26, 170012, 11156], [10, 32, 22, 26, 30790, 9880], [10, 27, 22, 26, 71154, 10380], [10, 9, 22, 26, 55192, 9722], [10, 13, 22, 26, 18915, 7701], [10, 28, 22, 26, 42811, 9701], [10, 42, 22, 26, 10731, 3930], [10, 37, 22, 26, 60334, 9481], [10, 10, 22, 26, 151171, 11714], [10, 29, 22, 26, 164442, 11582], [10, 39, 22, 26, 9021, 6302], [10, 81, 22, 25, 6942, 8112], [10, 41, 22, 25, 26100, 7938], [10, 18, 22, 25, 121982, 11478], [10, 34, 22, 24, 22076, 8684], [10, 77, 21, 18, 3211, 5529], [10, 72, 19, 17, 2291, 5593], [10, 35, 22, 14, 5920, 2730], [10, 73, 21, 13, 6089, 2829], [10, 31, 18, 7, 3206, 2983], [10, 86, 11, 12, 1056, 840], [10, 21, 11, 10, 1359, 2522], [10, 83, 12, 9, 997, 467], [10, 82, 11, 9, 2758, 2607], [10, 36, 12, 5, 1132, 6042], [10, 40, 11, 6, 742, 5138], [10, 22, 12, 4, 756, 2853], [10, 87, 7, 7, 1408, 3250], [10, 88, 8, 3, 498, 5452], [10, 89, 8, 3, 758, 3105], [11, 0, 11, 22, 841949, 15576], [11, 8, 11, 22, 78296, 11009], [11, 26, 11, 22, 8554, 9425], [11, 2, 11, 22, 152795, 12360], [11, 5, 11, 22, 71765, 10953], [11, 3, 11, 22, 525231, 13982], [11, 80, 9, 18, 2418, 844], [11, 33, 11, 22, 19839, 9406], [11, 24, 11, 22, 153882, 11828], [11, 32, 11, 22, 25854, 10202], [11, 27, 11, 22, 58814, 10572], [11, 9, 11, 22, 41178, 9668], [11, 13, 11, 22, 15315, 7891], [11, 28, 11, 22, 33229, 10002], [11, 34, 11, 22, 16407, 9111], [11, 42, 11, 22, 4190, 4579], [11, 37, 11, 22, 50260, 9318], [11, 10, 11, 22, 113726, 11986], [11, 29, 11, 22, 139399, 11963], [11, 41, 11, 22, 20894, 7783], [11, 18, 11, 22, 105183, 11660], [11, 81, 10, 22, 5530, 8461], [11, 39, 10, 22, 7370, 6992], [11, 73, 8, 21, 5616, 3127], [11, 35, 7, 22, 4582, 3057], [11, 77, 8, 21, 2539, 5868], [11, 72, 8, 19, 1869, 6124], [11, 31, 5, 18, 3068, 3131], [11, 82, 6, 11, 1627, 2492], [11, 83, 5, 12, 1063, 668], [11, 36, 4, 12, 1092, 6183], [11, 86, 4, 11, 1049, 1375], [11, 21, 3, 11, 1012, 4718], [11, 87, 3, 7, 524, 2700], [12, 0, 4, 6, 15007, 13079], [12, 1, 4, 6, 1662, 4688], [12, 25, 4, 6, 4985, 8839], [12, 3, 4, 6, 4961, 8130], [12, 4, 3, 6, 1231, 8558], [12, 2, 4, 5, 964, 4517], [12, 8, 3, 3, 306, 1323], [12, 21, 4, 6, 1622, 4881], [12, 67, 4, 6, 3731, 7606], [12, 66, 4, 6, 767, 3474], [12, 22, 4, 6, 1395, 5075], [12, 28, 4, 4, 586, 2635], [12, 50, 4, 4, 668, 1597], [12, 90, 3, 5, 617, 794], [12, 24, 4, 3, 458, 911], [13, 0, 3, 6, 14546, 13819], [13, 25, 3, 6, 5630, 9923], [13, 3, 3, 6, 5067, 7903], [13, 2, 3, 5, 534, 4300], [13, 21, 3, 6, 1472, 4123], [13, 67, 3, 6, 4043, 9131], [13, 22, 3, 6, 1203, 4798], [13, 28, 3, 4, 797, 2764], [13, 50, 3, 4, 642, 2146], [13, 24, 3, 3, 640, 1194], [14, 0, 11, 6, 106096, 15861], [14, 26, 11, 6, 4100, 7225], [14, 6, 11, 6, 3887, 9247], [14, 1, 11, 6, 53373, 13695], [14, 4, 11, 6, 22226, 11662], [14, 7, 11, 6, 4546, 7579], [14, 3, 11, 6, 10817, 8474], [14, 2, 10, 6, 4086, 6434], [14, 91, 6, 6, 807, 2363], [14, 92, 11, 6, 1720, 5233], [14, 93, 11, 6, 20725, 11934], [14, 94, 11, 6, 4392, 9459], [14, 95, 11, 6, 2525, 4747], [14, 20, 11, 6, 18927, 11591], [14, 96, 10, 6, 24325, 11756], [14, 21, 10, 5, 6141, 7677], [14, 51, 10, 5, 2780, 6880], [14, 47, 9, 6, 752, 3754], [14, 52, 9, 5, 3223, 6866], [14, 90, 9, 5, 2965, 2936], [14, 28, 7, 5, 738, 1077], [14, 97, 5, 6, 770, 2482], [14, 98, 6, 5, 797, 1955], [15, 0, 11, 14, 67065, 14825], [15, 1, 11, 14, 37639, 11940], [15, 4, 10, 14, 10004, 10432], [15, 25, 9, 13, 6768, 4687], [15, 3, 9, 13, 6274, 9291], [15, 6, 8, 10, 1859, 8530], [15, 2, 7, 11, 1156, 6910], [15, 7, 9, 8, 1734, 6559], [15, 99, 11, 14, 30957, 10420], [15, 20, 10, 14, 9539, 10297], [15, 100, 9, 13, 5704, 4197], [15, 19, 8, 10, 3357, 7678], [15, 22, 8, 7, 832, 6130], [15, 21, 7, 7, 1107, 5322], [15, 52, 7, 7, 646, 5245], [15, 28, 8, 5, 1519, 6435], [15, 101, 8, 5, 1372, 7374], [15, 102, 6, 6, 725, 6241], [16, 0, 18, 9, 287573, 15381], [16, 8, 18, 9, 280570, 15050], [16, 25, 17, 8, 6608, 10712], [16, 33, 18, 9, 110115, 13902], [16, 37, 18, 9, 155849, 13475], [16, 40, 16, 8, 5430, 10527], [16, 103, 15, 8, 2010, 6228], [16, 43, 11, 6, 2416, 2609], [17, 0, 162, 99, 1198922, 11680], [17, 2, 162, 99, 347580, 9223], [17, 3, 162, 99, 608338, 9910], [17, 8, 159, 99, 137129, 5996], [17, 5, 156, 98, 84501, 4853], [17, 26, 144, 94, 19203, 3524], [17, 24, 162, 99, 317720, 7457], [17, 32, 160, 98, 53172, 5083], [17, 18, 160, 98, 170319, 7350], [17, 29, 161, 94, 57040, 3967], [17, 9, 157, 96, 82045, 3749], [17, 28, 157, 96, 37459, 2392], [17, 27, 145, 87, 42647, 3394], [17, 73, 135, 90, 54030, 2432], [17, 10, 145, 79, 56207, 3455], [17, 33, 130, 83, 18127, 1922], [17, 43, 130, 82, 32998, 2336], [17, 31, 126, 78, 35290, 1876], [17, 51, 119, 78, 11043, 3176], [17, 34, 144, 50, 69150, 4628], [17, 35, 109, 76, 25597, 1628], [17, 30, 107, 66, 10121, 1790], [17, 23, 97, 67, 15031, 1294], [17, 39, 91, 71, 8535, 1000], [17, 13, 110, 44, 6576, 991], [17, 41, 70, 82, 13420, 1165], [17, 42, 97, 13, 14719, 2549], [17, 21, 76, 23, 8550, 1628], [17, 77, 36, 55, 3595, 1564], [17, 87, 51, 31, 3468, 738], [17, 38, 36, 44, 3826, 1216], [17, 72, 30, 27, 1730, 1488], [17, 53, 15, 13, 1129, 907], [18, 0, 35, 35, 157612, 16493], [18, 3, 35, 35, 56577, 11050], [18, 1, 34, 35, 39526, 13573], [18, 2, 35, 27, 16415, 9080], [18, 25, 35, 26, 20305, 9510], [18, 8, 29, 26, 19867, 9194], [18, 26, 23, 7, 1834, 2733], [18, 4, 13, 6, 757, 5103], [18, 10, 35, 35, 38467, 10435], [18, 68, 33, 34, 13979, 10772], [18, 66, 33, 33, 22323, 12252], [18, 67, 35, 25, 19213, 9721], [18, 33, 26, 25, 9168, 7795], [18, 31, 31, 15, 4943, 2136], [18, 24, 28, 16, 4872, 1620], [18, 69, 31, 13, 2824, 8531], [18, 23, 18, 22, 7181, 6795], [18, 9, 25, 13, 2067, 3716], [18, 13, 28, 9, 3692, 4984], [18, 22, 19, 15, 3358, 3784], [18, 73, 15, 14, 2773, 972], [18, 53, 21, 7, 1634, 1341], [18, 21, 18, 9, 1222, 2694], [18, 70, 11, 7, 986, 6420], [19, 0, 25, 10, 111155, 17758], [19, 2, 25, 10, 14229, 10829], [19, 25, 25, 10, 17519, 12048], [19, 3, 25, 10, 40913, 12755], [19, 1, 24, 10, 24490, 14921], [19, 8, 23, 6, 10423, 8860], [19, 26, 18, 5, 1549, 3547], [19, 4, 10, 3, 576, 5970], [19, 67, 25, 10, 16541, 11507], [19, 10, 25, 10, 27545, 11752], [19, 68, 23, 10, 8536, 11353], [19, 66, 23, 10, 13780, 13191], [19, 31, 24, 7, 3814, 2669], [19, 69, 24, 7, 2298, 9310], [19, 24, 20, 8, 3548, 1827], [19, 13, 22, 6, 3347, 6799], [19, 33, 20, 6, 4274, 7877], [19, 72, 21, 4, 5091, 7862], [19, 9, 20, 5, 1594, 5396], [19, 53, 16, 5, 1356, 1607], [19, 22, 11, 8, 2279, 5363], [19, 18, 16, 3, 1402, 8586], [19, 21, 12, 6, 919, 3058], [19, 23, 14, 4, 3985, 8205], [19, 73, 12, 3, 1631, 1914], [19, 14, 6, 8, 612, 8002], [19, 70, 5, 6, 707, 7594], [20, 0, 6, 27, 51920, 12387], [20, 3, 6, 27, 21576, 8461], [20, 2, 6, 23, 6925, 7690], [20, 25, 6, 23, 12447, 8839], [20, 26, 6, 22, 2164, 4916], [20, 44, 5, 15, 1834, 1639], [20, 5, 5, 15, 951, 1446], [20, 21, 5, 25, 9300, 7325], [20, 100, 6, 23, 11718, 8660], [20, 52, 5, 23, 2258, 7189], [20, 13, 6, 16, 1103, 1932], [21, 0, 6, 22, 7258, 10789], [21, 4, 6, 22, 5085, 9290], [21, 6, 5, 21, 1870, 6993], [21, 71, 6, 22, 4359, 8611], [22, 0, 5, 24, 15455, 10519], [22, 1, 5, 24, 15454, 10519], [22, 66, 5, 21, 3520, 7425], [23, 0, 471, 273, 1674695, 19388], [23, 104, 457, 269, 151397, 11633], [23, 105, 459, 265, 1046365, 18667], [23, 106, 439, 260, 213574, 10084], [23, 107, 439, 242, 120021, 10408], [23, 108, 381, 225, 91478, 8135], [23, 7, 179, 129, 11191, 3331], [23, 6, 149, 106, 9518, 3496], [23, 2, 105, 41, 6283, 4004], [23, 4, 60, 20, 4987, 4993], [23, 3, 31, 10, 1322, 2174], [23, 109, 457, 269, 150645, 11619], [23, 110, 439, 260, 341534, 16188], [23, 111, 433, 256, 124284, 12936], [23, 112, 434, 250, 188340, 14815], [23, 113, 412, 246, 109093, 13141], [23, 114, 406, 238, 113760, 9135], [23, 115, 408, 231, 53349, 10915], [23, 116, 384, 232, 81963, 10903], [23, 117, 378, 218, 89076, 8143], [23, 118, 350, 217, 55114, 12213], [23, 119, 345, 179, 39876, 8195], [23, 120, 330, 193, 88401, 5676], [23, 121, 314, 204, 41999, 9880], [23, 122, 335, 182, 30883, 10856], [23, 123, 191, 100, 56646, 10135], [23, 124, 148, 106, 9473, 3496], [23, 125, 143, 110, 7828, 3121], [23, 126, 144, 84, 7711, 9846], [23, 127, 157, 49, 16807, 6012], [23, 59, 85, 35, 4621, 3874], [23, 128, 57, 31, 5555, 4228], [23, 64, 59, 20, 4933, 4968], [23, 101, 17, 10, 1065, 2643], [23, 129, 11, 9, 691, 2628], [24, 0, 21, 273, 675513, 20616], [24, 104, 20, 269, 69867, 13715], [24, 105, 21, 265, 427215, 20013], [24, 106, 17, 260, 80218, 11700], [24, 107, 17, 242, 43737, 11933], [24, 108, 14, 225, 34257, 9836], [24, 7, 8, 129, 5105, 5570], [24, 2, 6, 41, 1807, 4485], [24, 109, 20, 269, 69367, 13670], [24, 110, 21, 260, 140627, 17943], [24, 111, 20, 256, 53348, 14783], [24, 112, 19, 250, 72440, 16609], [24, 113, 19, 246, 43957, 14991], [24, 114, 17, 238, 46474, 11031], [24, 116, 17, 232, 37203, 13348], [24, 115, 17, 231, 20346, 12989], [24, 117, 14, 218, 33196, 9781], [24, 118, 13, 217, 22232, 14349], [24, 121, 16, 204, 18154, 12253], [24, 120, 14, 193, 29293, 7190], [24, 122, 11, 182, 11213, 12718], [24, 119, 10, 179, 12988, 9654], [24, 125, 6, 110, 3779, 5321], [24, 123, 11, 100, 23405, 12587], [24, 127, 6, 49, 4835, 4708], [24, 59, 6, 35, 1355, 3974], [25, 0, 40, 145, 632820, 20704], [25, 105, 40, 145, 410239, 20281], [25, 104, 39, 144, 78603, 13969], [25, 108, 33, 125, 41980, 10080], [25, 6, 29, 128, 18516, 7883], [25, 106, 34, 113, 49736, 10752], [25, 7, 30, 116, 11561, 5846], [25, 107, 36, 95, 16456, 7595], [25, 2, 8, 37, 1633, 4068], [25, 109, 39, 143, 66450, 13442], [25, 111, 39, 133, 47694, 15275], [25, 113, 38, 133, 43834, 15694], [25, 116, 36, 135, 47818, 14736], [25, 115, 38, 131, 19481, 13255], [25, 110, 39, 130, 129514, 18624], [25, 112, 39, 123, 60778, 16721], [25, 124, 29, 128, 18387, 7888], [25, 117, 32, 124, 41002, 10041], [25, 118, 33, 121, 23589, 14760], [25, 121, 32, 115, 21506, 13235], [25, 56, 30, 114, 9605, 5415], [25, 114, 30, 111, 35304, 10076], [25, 122, 36, 93, 10836, 12466], [25, 120, 24, 67, 12778, 5467], [25, 119, 23, 61, 7275, 7327], [25, 126, 20, 54, 3001, 10756], [25, 127, 16, 43, 3274, 2507], [25, 69, 7, 30, 1273, 3887], [25, 123, 6, 11, 4903, 9930], [26, 0, 3, 3, 12317, 17210], [26, 6, 3, 3, 528, 8205], [26, 1, 3, 3, 5114, 15245], [26, 4, 3, 3, 1442, 11112], [26, 2, 3, 3, 552, 6124], [26, 7, 3, 3, 2947, 13510], [26, 3, 3, 3, 1360, 9101], [26, 130, 3, 3, 1580, 12197], [26, 92, 3, 3, 332, 5910], [26, 93, 3, 3, 1930, 12914], [26, 10, 3, 3, 907, 7609], [26, 101, 3, 3, 1257, 10413], [27, 0, 7, 8, 13143, 13074], [27, 1, 6, 8, 2518, 9579], [27, 4, 7, 7, 2171, 6462], [27, 25, 7, 7, 2276, 4505], [27, 6, 6, 5, 704, 3437], [27, 3, 5, 6, 1947, 5195], [27, 8, 5, 5, 2117, 4680], [27, 71, 6, 7, 1784, 6838], [27, 131, 6, 6, 1552, 4849], [27, 66, 6, 6, 811, 5848], [28, 0, 9, 3, 64760, 17594], [28, 132, 7, 3, 52280, 16983], [29, 0, 11, 11, 107394, 12809], [29, 2, 11, 11, 52046, 11921], [29, 80, 11, 11, 3390, 1429], [29, 133, 9, 9, 40520, 6609], [29, 18, 11, 11, 33660, 11196], [29, 134, 9, 9, 4249, 2713], [29, 32, 9, 9, 2612, 8013], [29, 135, 9, 9, 18851, 3065], [29, 34, 9, 9, 13002, 9224], [29, 86, 8, 8, 1429, 1366], [29, 136, 8, 8, 16429, 4335], [29, 83, 8, 8, 1560, 587], [29, 72, 5, 5, 581, 3097], [30, 0, 11, 11, 101680, 12773], [30, 2, 11, 11, 45491, 11735], [30, 80, 10, 10, 2880, 1694], [30, 133, 9, 9, 51902, 7530], [30, 26, 5, 5, 662, 6391], [30, 18, 11, 11, 31234, 11194], [30, 32, 9, 9, 2250, 6450], [30, 135, 9, 9, 24234, 4321], [30, 86, 9, 9, 1424, 1363], [30, 34, 9, 9, 7928, 8888], [30, 136, 8, 8, 22829, 4746], [30, 134, 7, 7, 2120, 2038], [30, 83, 7, 7, 1206, 702], [30, 72, 6, 6, 1019, 2573], [30, 81, 5, 5, 458, 5049], [31, 0, 11, 11, 70062, 13218], [31, 5, 11, 11, 6199, 8041], [31, 3, 11, 11, 63862, 13153], [31, 9, 11, 11, 30292, 10925], [31, 28, 11, 11, 3255, 6657], [31, 10, 11, 11, 17066, 10812], [31, 13, 9, 9, 1782, 4833], [31, 27, 8, 8, 4609, 8183], [31, 29, 8, 8, 4052, 8556], [32, 0, 11, 11, 62675, 13090], [32, 5, 11, 11, 4230, 7691], [32, 3, 11, 11, 58443, 12958], [32, 9, 11, 11, 28146, 10804], [32, 28, 11, 11, 4376, 6954], [32, 10, 11, 11, 14217, 10446], [32, 29, 9, 9, 3395, 7383], [32, 27, 8, 8, 2478, 7082], [32, 13, 8, 8, 977, 3370], [32, 42, 5, 5, 1529, 5942], [33, 0, 9, 9, 4501, 8288], [33, 8, 7, 7, 3150, 7094], [34, 0, 3, 3, 13245, 16088], [34, 6, 3, 3, 1808, 11039], [34, 1, 3, 3, 4373, 14040], [34, 4, 3, 3, 5176, 13455], [34, 7, 3, 3, 1877, 10488], [34, 137, 3, 3, 1575, 9714], [34, 92, 3, 3, 708, 8751], [34, 138, 3, 3, 297, 8008], [34, 19, 3, 3, 593, 9226], [34, 12, 3, 3, 3135, 12597], [34, 20, 3, 3, 823, 9661], [34, 139, 3, 3, 688, 8292], [34, 17, 3, 3, 3165, 12827], [35, 0, 3, 3, 32981, 15084], [35, 8, 3, 3, 2047, 8704], [35, 44, 3, 3, 801, 5048], [35, 2, 3, 3, 12450, 13041], [35, 5, 3, 3, 3698, 9577], [35, 25, 3, 3, 1244, 8763], [35, 3, 3, 3, 12172, 12467], [35, 21, 3, 3, 4195, 9480], [35, 140, 3, 3, 1551, 7163], [35, 72, 3, 3, 600, 7341], [35, 15, 3, 3, 571, 4675], [35, 27, 3, 3, 2332, 7413], [35, 9, 3, 3, 2541, 8511], [35, 52, 3, 3, 3357, 10788], [35, 13, 3, 3, 468, 2906], [35, 28, 3, 3, 1506, 4795], [35, 141, 3, 3, 4984, 10723], [35, 142, 3, 3, 439, 4569], [35, 22, 3, 3, 943, 5313], [36, 0, 18, 18, 44604, 5064], [36, 2, 17, 18, 9511, 2156], [36, 3, 17, 18, 25918, 1493], [36, 5, 8, 9, 3257, 1061], [36, 8, 8, 8, 5046, 2179], [36, 10, 15, 16, 1788, 606], [36, 31, 13, 13, 2856, 919], [36, 18, 13, 12, 4013, 1094], [36, 32, 8, 11, 972, 814], [36, 21, 9, 8, 1179, 428], [36, 24, 8, 8, 17507, 5649], [36, 73, 8, 8, 4081, 1381], [36, 35, 8, 8, 2462, 991], [36, 29, 7, 8, 1312, 613], [36, 9, 6, 8, 1158, 523], [36, 28, 6, 8, 1236, 771], [37, 0, 28, 8, 9764, 8897], [37, 26, 23, 6, 2429, 3507], [37, 2, 21, 6, 2249, 3399], [37, 8, 16, 8, 3011, 2455], [38, 0, 22, 74, 197570, 13847], [38, 1, 22, 60, 65068, 11611], [38, 19, 17, 42, 30452, 9646], [38, 16, 17, 42, 18242, 8278], [38, 99, 5, 8, 2066, 3427], [39, 0, 15, 22, 99508, 13770], [39, 1, 15, 22, 89065, 13396], [39, 3, 7, 14, 2240, 1614], [39, 2, 8, 7, 1507, 1662], [39, 19, 15, 22, 71655, 12459], [39, 16, 9, 20, 11143, 7092], [40, 0, 18, 28, 154505, 16728], [40, 2, 17, 28, 110169, 15276], [40, 3, 17, 23, 21526, 7793], [40, 1, 17, 20, 7480, 9713], [40, 5, 16, 19, 6567, 4959], [40, 8, 14, 15, 3320, 3893], [40, 6, 9, 16, 1311, 3040], [40, 4, 8, 9, 763, 3504], [40, 26, 10, 3, 474, 3148], [40, 25, 8, 5, 714, 2855], [40, 65, 4, 5, 308, 1174], [40, 11, 17, 27, 100493, 15260], [40, 10, 17, 21, 15735, 6990], [40, 143, 16, 19, 6428, 4928], [40, 33, 14, 15, 3153, 3856], [40, 9, 15, 14, 4162, 2808], [40, 14, 13, 16, 4051, 6273], [40, 15, 10, 15, 3169, 2552], [40, 16, 12, 13, 1837, 7935], [40, 92, 9, 15, 1222, 3048], [40, 52, 4, 11, 978, 2885], [40, 144, 6, 7, 674, 2724], [40, 18, 4, 9, 632, 1948], [40, 145, 8, 3, 595, 2943], [40, 19, 6, 3, 261, 3674], [40, 74, 4, 5, 307, 1172], [40, 13, 4, 4, 341, 1728], [40, 146, 3, 4, 259, 4510], [41, 0, 32, 28, 224345, 17496], [41, 2, 32, 28, 166583, 16022], [41, 3, 31, 23, 20806, 7062], [41, 1, 32, 20, 17600, 12768], [41, 5, 27, 19, 5847, 3728], [41, 8, 25, 15, 5376, 4339], [41, 6, 17, 16, 1666, 2993], [41, 4, 17, 9, 2089, 5168], [41, 26, 16, 3, 857, 4316], [41, 65, 4, 5, 244, 1182], [41, 11, 32, 27, 148022, 15935], [41, 10, 31, 21, 13836, 5484], [41, 143, 27, 19, 5742, 3725], [41, 16, 32, 13, 8485, 10201], [41, 14, 27, 16, 6157, 8126], [41, 33, 25, 15, 5008, 4139], [41, 9, 24, 14, 4584, 3120], [41, 52, 26, 11, 4897, 6046], [41, 15, 21, 15, 3973, 3449], [41, 31, 19, 12, 2481, 1518], [41, 92, 15, 15, 1481, 3134], [41, 19, 23, 3, 1582, 9204], [41, 146, 21, 4, 1301, 8144], [41, 13, 17, 4, 779, 3004], [41, 18, 11, 9, 1136, 1642], [41, 141, 3, 8, 1162, 1904], [41, 74, 4, 5, 244, 1182], [41, 59, 4, 3, 182, 2268], [41, 30, 3, 3, 230, 1947], [42, 0, 32, 18, 196240, 17738], [42, 1, 32, 17, 15750, 12839], [42, 2, 32, 17, 133134, 16223], [42, 3, 31, 17, 24992, 8746], [42, 5, 27, 16, 7620, 5243], [42, 8, 25, 14, 6472, 4501], [42, 26, 16, 10, 1133, 3245], [42, 6, 17, 9, 1083, 3335], [42, 4, 17, 8, 2066, 4301], [42, 147, 3, 7, 321, 4569], [42, 65, 4, 4, 236, 1109], [42, 11, 32, 17, 116767, 15948], [42, 10, 31, 17, 17107, 7498], [42, 16, 32, 12, 8416, 10388], [42, 143, 27, 16, 7434, 5084], [42, 14, 27, 13, 4570, 7890], [42, 33, 25, 14, 6113, 4297], [42, 9, 24, 15, 5534, 3028], [42, 15, 21, 10, 4526, 3607], [42, 52, 26, 4, 4093, 7162], [42, 19, 23, 6, 1655, 6908], [42, 92, 15, 9, 945, 3350], [42, 146, 21, 3, 1294, 8304], [42, 13, 17, 4, 770, 2515], [42, 12, 12, 5, 1364, 3944], [42, 18, 11, 4, 860, 1968], [42, 77, 8, 3, 373, 3196], [42, 53, 5, 5, 295, 2269], [42, 148, 3, 6, 242, 4124], [42, 74, 4, 4, 235, 1106], [43, 0, 4, 3, 24466, 13393], [43, 106, 4, 3, 16594, 11812], [43, 107, 3, 3, 3600, 5804], [43, 104, 3, 3, 857, 5309], [43, 120, 4, 3, 8390, 9218], [43, 149, 3, 3, 857, 5309], [44, 0, 4, 3, 19057, 13370], [44, 107, 4, 3, 1623, 5235], [44, 104, 4, 3, 821, 5773], [44, 106, 4, 3, 14780, 11753], [44, 120, 4, 3, 10418, 10902], [44, 149, 4, 3, 821, 5773], [44, 114, 3, 3, 2577, 9080], [44, 119, 3, 3, 1185, 5007], [45, 0, 4, 3, 24130, 13320], [45, 104, 4, 3, 926, 5705], [45, 106, 4, 3, 21555, 12289], [45, 107, 3, 3, 646, 4927], [45, 149, 4, 3, 926, 5705], [45, 114, 3, 3, 7054, 8463], [45, 120, 3, 3, 4922, 9349], [46, 0, 6, 8, 52937, 13089], [46, 3, 4, 5, 13506, 8934], [46, 8, 4, 4, 12992, 8364], [46, 25, 4, 4, 10332, 8577], [46, 5, 3, 3, 285, 883], [46, 100, 4, 3, 3827, 8119], [46, 23, 3, 4, 6238, 3871], [46, 33, 3, 3, 1676, 2472], [46, 140, 3, 3, 1185, 3948], [47, 0, 3, 3, 2830, 10271], [47, 3, 3, 3, 752, 3934], [47, 22, 3, 3, 400, 2405], [48, 0, 12, 23, 124877, 16550], [48, 2, 12, 23, 73613, 14335], [48, 3, 12, 23, 32626, 10756], [48, 1, 11, 23, 5522, 10975], [48, 5, 11, 20, 6031, 4335], [48, 8, 12, 15, 2512, 4127], [48, 26, 5, 10, 964, 4913], [48, 25, 6, 6, 515, 2891], [48, 133, 6, 4, 891, 1273], [48, 11, 12, 23, 40716, 13096], [48, 10, 11, 22, 10040, 7480], [48, 15, 10, 22, 17164, 11355], [48, 9, 10, 19, 7252, 7970], [48, 14, 10, 17, 2013, 5847], [48, 21, 10, 16, 4358, 4486], [48, 72, 10, 16, 1878, 5179], [48, 27, 9, 15, 2124, 4004], [48, 52, 7, 17, 3668, 7696], [48, 33, 11, 12, 1435, 3085], [48, 31, 10, 13, 4742, 1090], [48, 28, 8, 14, 2815, 3428], [48, 16, 3, 19, 1927, 10254], [48, 13, 5, 11, 936, 2864], [48, 18, 3, 10, 555, 3719], [48, 30, 6, 6, 1495, 4488], [48, 23, 5, 7, 477, 1872], [48, 150, 3, 8, 897, 2510], [48, 146, 5, 6, 663, 7032], [48, 22, 4, 7, 499, 2608], [48, 135, 6, 4, 829, 1194], [48, 38, 5, 4, 1369, 2797], [48, 141, 4, 5, 503, 3150], [48, 140, 3, 3, 163, 1998], [48, 36, 3, 3, 565, 4559], [49, 0, 21, 23, 139557, 16110], [49, 2, 21, 23, 85275, 13938], [49, 3, 21, 23, 32383, 9463], [49, 1, 18, 23, 8069, 10916], [49, 5, 13, 20, 7085, 4676], [49, 8, 14, 15, 2074, 3202], [49, 26, 9, 10, 876, 3723], [49, 25, 4, 6, 458, 3173], [49, 4, 4, 4, 396, 2961], [49, 6, 3, 4, 323, 3878], [49, 133, 3, 4, 647, 1361], [49, 11, 21, 23, 46359, 12843], [49, 15, 21, 22, 20662, 10833], [49, 10, 19, 22, 11170, 5780], [49, 16, 16, 19, 3636, 8487], [49, 9, 15, 19, 6997, 4844], [49, 14, 14, 17, 2653, 5034], [49, 52, 13, 17, 3953, 6494], [49, 72, 12, 16, 1595, 4243], [49, 27, 11, 15, 2909, 2915], [49, 21, 9, 16, 4976, 5550], [49, 31, 11, 13, 4930, 980], [49, 28, 10, 14, 2458, 2840], [49, 33, 11, 12, 1016, 1884], [49, 13, 8, 11, 884, 1944], [49, 18, 8, 10, 992, 3377], [49, 150, 8, 8, 1864, 1932], [49, 32, 6, 6, 596, 2581], [49, 143, 6, 6, 1196, 408], [49, 146, 6, 6, 698, 6979], [49, 22, 5, 7, 873, 2512], [49, 30, 5, 6, 2515, 5766], [49, 29, 4, 7, 1286, 1646], [49, 23, 3, 7, 369, 1901], [49, 141, 4, 5, 870, 4354], [49, 19, 4, 5, 285, 3632], [49, 151, 4, 4, 293, 2925], [49, 152, 4, 4, 449, 1594], [49, 38, 4, 4, 1051, 1694], [49, 24, 3, 4, 922, 973], [49, 140, 4, 3, 226, 1582], [49, 135, 3, 4, 618, 1322], [49, 144, 3, 3, 214, 1978], [49, 92, 3, 3, 237, 4114], [50, 0, 21, 12, 126642, 16301], [50, 2, 21, 12, 77638, 14377], [50, 3, 21, 12, 29871, 9296], [50, 1, 18, 11, 5505, 10191], [50, 8, 14, 12, 2324, 3057], [50, 5, 13, 11, 6598, 4106], [50, 26, 9, 5, 1012, 4701], [50, 25, 4, 6, 493, 3625], [50, 133, 3, 6, 924, 1913], [50, 11, 21, 12, 40527, 13058], [50, 15, 21, 10, 18492, 11323], [50, 10, 19, 11, 9610, 6924], [50, 9, 15, 10, 5535, 5351], [50, 14, 14, 10, 1950, 5473], [50, 33, 11, 11, 1283, 1918], [50, 72, 12, 10, 1535, 4168], [50, 31, 11, 10, 7448, 1114], [50, 27, 11, 9, 2065, 2821], [50, 52, 13, 7, 2279, 6984], [50, 21, 9, 10, 4278, 6291], [50, 16, 16, 3, 2519, 9725], [50, 28, 10, 8, 2733, 3179], [50, 13, 8, 5, 864, 3565], [50, 150, 8, 3, 1413, 2159], [50, 30, 5, 6, 3176, 5658], [50, 146, 6, 5, 743, 6371], [50, 18, 8, 3, 675, 2696], [50, 135, 3, 6, 885, 1871], [50, 38, 4, 5, 1170, 2758], [50, 22, 5, 4, 832, 2474], [50, 23, 3, 5, 318, 1570], [50, 141, 4, 4, 709, 3796], [50, 140, 4, 3, 215, 1506], [51, 0, 5, 4, 126417, 20900], [51, 8, 5, 4, 3978, 9187], [51, 1, 5, 4, 37507, 19427], [51, 2, 5, 4, 59068, 18247], [51, 3, 5, 4, 22721, 14817], [51, 25, 4, 4, 1364, 7717], [51, 153, 5, 4, 3193, 8326], [51, 31, 5, 4, 752, 1958], [51, 13, 5, 4, 1844, 8682], [51, 10, 5, 4, 13928, 14022], [51, 11, 5, 4, 46695, 17404], [51, 16, 5, 4, 9530, 14455], [51, 14, 5, 4, 24960, 17709], [51, 18, 5, 4, 3842, 11141], [51, 72, 4, 4, 620, 8807], [51, 30, 4, 4, 1892, 12629], [51, 9, 4, 4, 5310, 11065], [51, 52, 4, 4, 1258, 9024], [51, 59, 4, 4, 972, 8395], [51, 15, 3, 4, 2218, 15031], [51, 146, 4, 3, 335, 10638], [52, 0, 15, 8, 61027, 15448], [52, 1, 15, 8, 37627, 13321], [52, 91, 15, 6, 2462, 7706], [52, 3, 14, 7, 4943, 5440], [52, 4, 14, 6, 7335, 10024], [52, 7, 14, 6, 3092, 6842], [52, 97, 15, 6, 2395, 7574], [52, 93, 15, 6, 11448, 11707], [52, 95, 14, 6, 1475, 2872], [52, 20, 14, 6, 6735, 9746], [52, 94, 15, 4, 3328, 11082], [52, 21, 13, 5, 2599, 4289], [52, 96, 12, 6, 20767, 12339], [52, 90, 12, 3, 1057, 2633], [52, 154, 7, 3, 400, 3132], [52, 98, 3, 3, 211, 1972], [53, 0, 9, 7, 91229, 16941], [53, 1, 9, 7, 24963, 14246], [53, 4, 9, 7, 50697, 14809], [53, 6, 7, 6, 4146, 11002], [53, 3, 8, 5, 1882, 5810], [53, 2, 7, 5, 4446, 6840], [53, 5, 7, 4, 871, 2969], [53, 7, 6, 4, 2954, 10156], [53, 155, 9, 7, 49580, 14517], [53, 156, 9, 7, 24056, 13839], [53, 45, 7, 6, 2830, 10419], [53, 157, 6, 4, 1348, 9978], [53, 16, 4, 3, 570, 10836], [53, 20, 3, 3, 402, 4722], [54, 0, 43, 18, 335247, 18526], [54, 1, 43, 18, 120966, 16787], [54, 4, 43, 17, 202276, 17853], [54, 2, 41, 17, 7692, 9147], [54, 3, 19, 10, 2662, 6057], [54, 158, 43, 17, 130379, 17045], [54, 159, 43, 17, 117006, 16833], [54, 59, 39, 14, 4286, 7979], [54, 138, 37, 13, 5273, 9443], [54, 160, 24, 8, 63355, 15705], [54, 16, 19, 9, 1500, 10604], [54, 155, 17, 4, 2319, 8445], [54, 10, 13, 6, 1593, 5792], [54, 9, 10, 7, 653, 3141], [54, 18, 9, 6, 853, 5426], [54, 11, 8, 4, 1659, 9804], [55, 0, 3, 6, 88879, 14628], [55, 2, 3, 6, 10415, 11513], [55, 5, 3, 6, 10826, 10660], [55, 3, 3, 6, 55690, 13286], [55, 8, 3, 5, 5936, 9687], [55, 133, 3, 4, 4091, 1917], [55, 25, 3, 3, 327, 6780], [55, 24, 3, 6, 8594, 9556], [55, 32, 3, 6, 1597, 8001], [55, 27, 3, 6, 4196, 9470], [55, 30, 3, 6, 1043, 9031], [55, 9, 3, 6, 11590, 10941], [55, 13, 3, 6, 1132, 5745], [55, 28, 3, 6, 2905, 8310], [55, 10, 3, 6, 17444, 11651], [55, 29, 3, 6, 6270, 9345], [55, 87, 3, 5, 5014, 8148], [55, 37, 3, 5, 3221, 6334], [55, 41, 3, 5, 4897, 6353], [55, 18, 3, 5, 4112, 9678], [55, 39, 3, 5, 684, 5544], [55, 33, 3, 4, 1476, 5564], [55, 72, 3, 4, 742, 7322], [55, 161, 3, 4, 1229, 1369], [55, 35, 3, 4, 691, 3463], [55, 103, 3, 4, 732, 6822], [56, 0, 3, 6, 43806, 13619], [56, 2, 3, 6, 5357, 10986], [56, 3, 3, 6, 35819, 11858], [56, 26, 3, 5, 864, 8717], [56, 5, 3, 4, 477, 4688], [56, 28, 3, 6, 10884, 10149], [56, 29, 3, 6, 16478, 10647], [56, 21, 3, 5, 631, 4326], [56, 72, 3, 5, 1835, 9315], [56, 52, 3, 5, 1059, 9059], [56, 13, 3, 5, 2004, 6508], [56, 42, 3, 5, 875, 4211], [56, 10, 3, 5, 2051, 6853], [56, 24, 3, 4, 759, 1993], [56, 51, 3, 4, 671, 8572], [56, 22, 3, 4, 374, 3229], [56, 41, 3, 3, 604, 3794], [57, 0, 20, 16, 139678, 15996], [57, 1, 20, 16, 48895, 13498], [57, 2, 20, 16, 7153, 6361], [57, 25, 20, 16, 17679, 8224], [57, 3, 20, 16, 41841, 10616], [57, 4, 19, 13, 4515, 7153], [57, 8, 16, 11, 14060, 7699], [57, 44, 16, 7, 1234, 642], [57, 6, 13, 7, 871, 3831], [57, 7, 11, 4, 640, 3570], [57, 100, 20, 16, 16432, 7994], [57, 10, 20, 16, 25953, 9751], [57, 66, 20, 16, 13483, 11228], [57, 68, 20, 15, 31839, 12161], [57, 22, 17, 15, 4175, 3489], [57, 71, 19, 12, 4093, 7298], [57, 31, 17, 11, 2053, 643], [57, 59, 18, 9, 1963, 6443], [57, 21, 16, 10, 2771, 1958], [57, 33, 14, 11, 7790, 5015], [57, 24, 13, 11, 1698, 677], [57, 9, 16, 8, 2217, 2526], [57, 70, 14, 10, 1190, 1948], [57, 23, 12, 11, 4717, 5395], [57, 48, 14, 7, 1154, 633], [57, 13, 13, 7, 2185, 4158], [57, 14, 14, 6, 835, 5876], [57, 28, 8, 4, 787, 1381], [57, 29, 8, 4, 459, 804], [57, 73, 5, 5, 450, 408], [58, 0, 17, 17, 87735, 14938], [58, 4, 17, 17, 5447, 8095], [58, 2, 17, 17, 3830, 5839], [58, 25, 17, 17, 31379, 10290], [58, 3, 17, 17, 19730, 8031], [58, 1, 16, 17, 16052, 11731], [58, 8, 16, 13, 7408, 4506], [58, 44, 11, 9, 966, 491], [58, 6, 7, 7, 456, 1799], [58, 7, 8, 4, 593, 2080], [58, 55, 3, 3, 146, 1018], [58, 100, 17, 17, 29620, 10229], [58, 10, 17, 17, 9781, 6244], [58, 66, 16, 17, 9817, 11388], [58, 71, 16, 17, 4847, 7608], [58, 70, 16, 12, 1590, 2056], [58, 22, 10, 16, 2252, 2098], [58, 33, 12, 13, 2769, 3094], [58, 21, 14, 9, 1389, 954], [58, 9, 13, 10, 1075, 1228], [58, 13, 13, 10, 1347, 1168], [58, 59, 12, 11, 1137, 4676], [58, 24, 10, 12, 1550, 597], [58, 23, 11, 10, 3553, 3183], [58, 48, 11, 9, 908, 382], [58, 28, 8, 5, 608, 809], [58, 31, 7, 5, 465, 451], [58, 73, 7, 5, 456, 359], [58, 57, 4, 4, 241, 1966], [58, 62, 3, 3, 146, 1018], [59, 0, 4, 4, 32609, 13846], [59, 8, 4, 4, 4595, 4946], [59, 6, 4, 4, 415, 5204], [59, 1, 4, 4, 2923, 7650], [59, 4, 4, 4, 1727, 7478], [59, 44, 4, 4, 727, 1099], [59, 2, 4, 4, 1056, 3891], [59, 25, 4, 4, 13462, 10414], [59, 3, 4, 4, 6982, 8475], [59, 45, 4, 4, 339, 4059], [59, 21, 4, 4, 1936, 4707], [59, 24, 4, 4, 1058, 683], [59, 140, 4, 4, 2117, 3776], [59, 48, 4, 4, 717, 1080], [59, 162, 4, 4, 8405, 9322], [59, 50, 4, 4, 3219, 2055], [59, 66, 4, 4, 755, 5726], [59, 90, 4, 4, 1661, 1837], [59, 22, 4, 4, 2450, 5922], [59, 71, 4, 4, 1550, 7139], [59, 31, 4, 3, 751, 1288], [59, 73, 3, 4, 1414, 1625], [59, 13, 3, 4, 365, 1383], [59, 28, 4, 3, 725, 1701], [60, 0, 9, 5, 151537, 14028], [60, 2, 9, 5, 32588, 11416], [60, 5, 9, 5, 14108, 9835], [60, 80, 9, 5, 1234, 1112], [60, 3, 9, 5, 78668, 12146], [60, 8, 8, 5, 23699, 10797], [60, 25, 7, 5, 964, 6706], [60, 24, 9, 5, 12813, 7688], [60, 27, 9, 5, 8269, 7988], [60, 9, 9, 5, 13059, 9769], [60, 13, 9, 5, 1750, 4552], [60, 28, 9, 5, 3853, 7529], [60, 10, 9, 5, 26157, 10421], [60, 33, 8, 5, 3500, 7658], [60, 32, 8, 5, 3141, 7742], [60, 30, 8, 5, 3361, 9003], [60, 86, 9, 4, 623, 1110], [60, 37, 8, 5, 12616, 9015], [60, 29, 8, 5, 11092, 9471], [60, 103, 8, 5, 2482, 8378], [60, 18, 8, 5, 14385, 8804], [60, 87, 7, 5, 2331, 5018], [60, 34, 9, 3, 9930, 7324], [60, 42, 8, 4, 3790, 7412], [60, 39, 7, 5, 1575, 4782], [60, 31, 8, 3, 956, 2007], [60, 72, 8, 3, 661, 5706], [60, 35, 6, 5, 1724, 3307], [60, 21, 6, 4, 1194, 2965], [60, 38, 7, 3, 444, 3646], [60, 83, 6, 4, 564, 528], [60, 73, 5, 4, 903, 1524], [60, 40, 6, 3, 507, 6357], [60, 41, 4, 5, 3319, 7003], [60, 22, 4, 5, 433, 1690], [61, 0, 6, 6, 67539, 17148], [61, 107, 6, 6, 5873, 10697], [61, 2, 6, 6, 2928, 6232], [61, 7, 6, 6, 925, 5356], [61, 105, 6, 6, 18171, 15537], [61, 104, 6, 6, 3973, 11296], [61, 106, 6, 6, 30734, 13128], [61, 6, 6, 5, 1004, 5302], [61, 108, 6, 5, 2485, 5843], [61, 125, 6, 6, 804, 5078], [61, 118, 6, 6, 1061, 10141], [61, 110, 6, 6, 7524, 13579], [61, 69, 6, 6, 2726, 6141], [61, 120, 6, 6, 14799, 11274], [61, 127, 6, 6, 2077, 4398], [61, 116, 6, 6, 1535, 7896], [61, 149, 6, 6, 3972, 11292], [61, 111, 6, 6, 1661, 10299], [61, 114, 5, 6, 13792, 11874], [61, 112, 6, 5, 2451, 12971], [61, 115, 6, 5, 1095, 8910], [61, 117, 6, 5, 2466, 5697], [61, 113, 6, 5, 1578, 10545], [61, 124, 6, 5, 988, 5353], [61, 119, 6, 4, 2988, 9264], [61, 128, 5, 5, 1844, 6953], [61, 121, 5, 5, 747, 7961], [61, 122, 5, 3, 266, 6886], [61, 123, 4, 3, 739, 5371], [62, 0, 10, 11, 208658, 13640], [62, 8, 10, 11, 16161, 9778], [62, 2, 10, 11, 39250, 11382], [62, 5, 10, 11, 27463, 10185], [62, 3, 10, 11, 123465, 12430], [62, 25, 7, 11, 979, 6222], [62, 80, 6, 5, 796, 698], [62, 26, 3, 4, 173, 3580], [62, 33, 10, 11, 4858, 7301], [62, 24, 10, 11, 12686, 7254], [62, 27, 10, 11, 13954, 9405], [62, 30, 10, 11, 4749, 8381], [62, 9, 10, 11, 31331, 10423], [62, 13, 10, 11, 2323, 5003], [62, 35, 10, 11, 1843, 1632], [62, 28, 10, 11, 6305, 7563], [62, 37, 10, 11, 8198, 7767], [62, 10, 10, 11, 39093, 10770], [62, 29, 10, 11, 21076, 9764], [62, 41, 10, 11, 5253, 7147], [62, 18, 10, 11, 23719, 10034], [62, 32, 10, 10, 5105, 8535], [62, 87, 10, 10, 9457, 8866], [62, 34, 10, 10, 2551, 4934], [62, 39, 10, 10, 1843, 4957], [62, 72, 8, 11, 1452, 7186], [62, 103, 9, 10, 1721, 5916], [62, 21, 7, 11, 2297, 3075], [62, 38, 6, 10, 1286, 5366], [62, 42, 6, 8, 966, 2325], [62, 31, 6, 7, 823, 1811], [62, 36, 3, 8, 330, 6703], [62, 73, 5, 5, 491, 1102], [62, 150, 3, 3, 206, 2185], [62, 86, 3, 3, 300, 873], [62, 163, 3, 3, 216, 4057], [62, 83, 3, 3, 361, 289], [63, 0, 6, 11, 180887, 14200], [63, 8, 6, 11, 15863, 10447], [63, 2, 6, 11, 37624, 11827], [63, 5, 6, 11, 26841, 10651], [63, 25, 6, 11, 1015, 6508], [63, 3, 6, 11, 97875, 12752], [63, 26, 5, 4, 272, 4420], [63, 80, 3, 5, 534, 967], [63, 33, 6, 11, 4430, 8557], [63, 24, 6, 11, 7989, 7476], [63, 72, 6, 11, 1446, 7537], [63, 27, 6, 11, 12282, 9739], [63, 30, 6, 11, 5345, 9565], [63, 9, 6, 11, 25077, 10740], [63, 13, 6, 11, 2123, 5798], [63, 28, 6, 11, 5121, 8153], [63, 37, 6, 11, 8657, 8827], [63, 10, 6, 11, 30795, 11031], [63, 29, 6, 11, 17584, 10382], [63, 41, 6, 11, 4559, 7561], [63, 18, 6, 11, 19016, 10674], [63, 32, 6, 10, 6262, 8824], [63, 87, 6, 10, 11014, 8820], [63, 34, 6, 10, 4060, 6095], [63, 39, 6, 10, 1640, 5534], [63, 35, 4, 11, 1604, 2150], [63, 38, 5, 10, 1342, 5178], [63, 103, 5, 10, 1613, 6924], [63, 42, 5, 8, 1016, 2207], [63, 36, 3, 8, 330, 5821], [63, 31, 3, 7, 720, 2853], [63, 40, 4, 5, 368, 5518], [63, 163, 4, 3, 274, 4665], [64, 0, 6, 10, 163797, 14247], [64, 8, 6, 10, 12896, 10203], [64, 2, 6, 10, 35710, 11822], [64, 5, 6, 10, 25210, 10648], [64, 3, 6, 10, 87506, 12637], [64, 25, 6, 7, 652, 6191], [64, 80, 3, 6, 750, 690], [64, 26, 5, 3, 229, 4590], [64, 33, 6, 10, 3890, 8203], [64, 24, 6, 10, 8117, 7794], [64, 32, 6, 10, 6277, 9240], [64, 27, 6, 10, 9942, 9451], [64, 30, 6, 10, 4028, 9581], [64, 9, 6, 10, 22320, 10675], [64, 87, 6, 10, 12423, 9560], [64, 13, 6, 10, 1894, 5783], [64, 28, 6, 10, 5206, 8441], [64, 34, 6, 10, 3341, 6803], [64, 37, 6, 10, 7031, 8088], [64, 10, 6, 10, 25044, 10702], [64, 29, 6, 10, 19096, 10498], [64, 41, 6, 10, 3026, 6923], [64, 18, 6, 10, 20271, 10483], [64, 39, 6, 10, 1353, 5282], [64, 72, 6, 8, 1094, 7828], [64, 35, 4, 10, 1279, 1992], [64, 103, 5, 9, 1118, 6248], [64, 38, 5, 6, 544, 5490], [64, 42, 5, 6, 480, 2153], [64, 31, 3, 6, 405, 3002], [64, 163, 4, 3, 220, 4000], [64, 36, 3, 3, 176, 5615], [65, 0, 3, 3, 26407, 14850], [65, 8, 3, 3, 334, 1965], [65, 26, 3, 3, 277, 3509], [65, 1, 3, 3, 2216, 11442], [65, 2, 3, 3, 11119, 12421], [65, 5, 3, 3, 3389, 8851], [65, 3, 3, 3, 7739, 10360], [65, 21, 3, 3, 2685, 7157], [65, 164, 3, 3, 490, 5841], [65, 150, 3, 3, 820, 4449], [65, 15, 3, 3, 7040, 11590], [65, 27, 3, 3, 1771, 7367], [65, 9, 3, 3, 1864, 7231], [65, 152, 3, 3, 428, 2438], [65, 52, 3, 3, 614, 7246], [65, 28, 3, 3, 1238, 6087], [65, 141, 3, 3, 1403, 6556], [65, 19, 3, 3, 243, 4889], [65, 11, 3, 3, 389, 2848], [65, 16, 3, 3, 567, 7590], [66, 0, 9, 8, 98266, 14037], [66, 8, 9, 8, 21603, 10592], [66, 2, 9, 8, 11772, 10605], [66, 3, 9, 8, 62365, 12539], [66, 5, 9, 7, 2156, 5742], [66, 33, 9, 8, 3537, 7354], [66, 24, 9, 8, 5823, 4906], [66, 9, 9, 8, 13055, 9137], [66, 37, 9, 8, 12952, 8893], [66, 10, 9, 8, 35636, 11846], [66, 103, 9, 8, 4120, 7776], [66, 18, 9, 8, 8190, 9820], [66, 30, 9, 7, 1647, 6154], [66, 29, 8, 7, 3369, 3922], [66, 28, 8, 6, 1265, 2711], [66, 78, 7, 7, 820, 4036], [66, 32, 8, 5, 589, 2730], [66, 13, 7, 6, 849, 2411], [66, 21, 5, 6, 966, 2007], [66, 27, 5, 6, 534, 2054], [66, 38, 3, 4, 328, 3797], [66, 165, 3, 3, 320, 664], [67, 0, 6, 5, 114909, 14421], [67, 3, 6, 5, 111220, 13807], [67, 8, 6, 3, 1622, 8496], [67, 5, 5, 4, 913, 6746], [67, 24, 6, 5, 12414, 9497], [67, 9, 6, 5, 3066, 7930], [67, 13, 6, 5, 3853, 7781], [67, 28, 6, 5, 13504, 9546], [67, 10, 6, 5, 53003, 12999], [67, 29, 6, 5, 22131, 11579], [67, 42, 6, 4, 1866, 8194], [67, 37, 5, 3, 928, 5532], [68, 0, 11, 4, 122159, 17136], [68, 1, 10, 4, 121160, 16956], [68, 166, 10, 3, 37855, 16690], [68, 167, 8, 3, 82235, 14736], [69, 0, 3, 3, 54858, 17576], [69, 8, 3, 3, 11738, 9839], [69, 4, 3, 3, 28565, 16643], [69, 2, 3, 3, 5651, 8929], [69, 25, 3, 3, 5788, 11537], [69, 140, 3, 3, 10362, 9697], [69, 168, 3, 3, 2009, 7999], [69, 49, 3, 3, 1992, 10245], [69, 20, 3, 3, 2535, 11463], [69, 169, 3, 3, 24700, 16115], [70, 0, 9, 3, 41226, 16700], [70, 6, 9, 3, 2355, 11142], [70, 1, 9, 3, 14007, 14857], [70, 4, 9, 3, 13335, 13597], [70, 2, 9, 3, 3673, 10796], [70, 5, 9, 3, 1410, 5282], [70, 3, 9, 3, 4455, 9964], [70, 52, 9, 3, 1024, 7628], [70, 155, 9, 3, 11660, 13014], [70, 156, 9, 3, 11214, 14088], [70, 45, 8, 3, 1987, 10882], [70, 28, 8, 3, 1166, 4539], [70, 19, 8, 3, 1166, 11600], [70, 22, 8, 3, 884, 5603], [70, 72, 4, 3, 204, 5420], [70, 16, 4, 3, 737, 11144], [71, 0, 21, 6, 228645, 14423], [71, 8, 21, 6, 19745, 10390], [71, 2, 21, 6, 67395, 12138], [71, 5, 21, 6, 27440, 10857], [71, 3, 21, 6, 107202, 13208], [71, 80, 19, 6, 3074, 2121], [71, 25, 18, 6, 2449, 7098], [71, 26, 7, 3, 364, 4823], [71, 33, 21, 6, 3205, 7083], [71, 32, 21, 6, 10147, 9680], [71, 27, 21, 6, 15544, 10047], [71, 30, 21, 6, 13240, 9532], [71, 9, 21, 6, 33601, 10940], [71, 13, 21, 6, 3224, 7062], [71, 28, 21, 6, 6376, 8239], [71, 34, 21, 6, 7974, 8281], [71, 37, 21, 6, 12038, 9244], [71, 10, 21, 6, 30704, 11210], [71, 29, 21, 6, 19304, 10695], [71, 18, 21, 6, 32184, 10896], [71, 39, 20, 6, 2136, 6594], [71, 86, 18, 6, 1494, 1674], [71, 72, 17, 6, 1931, 6940], [71, 87, 17, 6, 7057, 6797], [71, 24, 18, 4, 5067, 6778], [71, 41, 17, 5, 2453, 6380], [71, 83, 15, 5, 1478, 848], [71, 103, 14, 6, 2646, 6780], [71, 31, 14, 5, 1534, 2459], [71, 38, 15, 4, 3852, 7537], [71, 163, 14, 3, 840, 6388], [71, 35, 13, 3, 2336, 3093], [71, 36, 11, 3, 787, 8371], [72, 0, 4, 3, 104189, 15966], [72, 6, 4, 3, 7691, 9851], [72, 1, 4, 3, 37215, 13786], [72, 4, 4, 3, 16924, 11701], [72, 44, 4, 3, 1402, 1486], [72, 2, 4, 3, 27599, 11350], [72, 7, 4, 3, 2087, 5022], [72, 25, 4, 3, 2197, 5144], [72, 137, 4, 3, 1326, 3525], [72, 48, 4, 3, 1388, 1439], [72, 72, 4, 3, 2366, 5955], [72, 15, 4, 3, 5443, 9074], [72, 52, 4, 3, 9564, 9577], [72, 162, 4, 3, 605, 1757], [72, 49, 4, 3, 1382, 3730], [72, 141, 4, 3, 5287, 6788], [72, 154, 4, 3, 8334, 9232], [72, 19, 4, 3, 12201, 12302], [72, 12, 4, 3, 3681, 7945], [72, 20, 4, 3, 4609, 8784], [72, 16, 4, 3, 5666, 7543], [72, 17, 4, 3, 17731, 11443], [73, 0, 3, 3, 91738, 16057], [73, 6, 3, 3, 3079, 8240], [73, 1, 3, 3, 38888, 13944], [73, 4, 3, 3, 16611, 12040], [73, 2, 3, 3, 22508, 10806], [73, 7, 3, 3, 2783, 7277], [73, 25, 3, 3, 3247, 7800], [73, 137, 3, 3, 1381, 5087], [73, 72, 3, 3, 1622, 4530], [73, 15, 3, 3, 3989, 8692], [73, 52, 3, 3, 7312, 6661], [73, 162, 3, 3, 716, 3006], [73, 49, 3, 3, 2215, 6370], [73, 141, 3, 3, 4533, 6485], [73, 154, 3, 3, 9982, 10306], [73, 19, 3, 3, 13754, 12145], [73, 12, 3, 3, 2958, 9507], [73, 20, 3, 3, 3444, 9315], [73, 16, 3, 3, 5853, 10837], [73, 17, 3, 3, 17997, 11477], [74, 0, 3, 4, 114079, 16352], [74, 8, 3, 4, 3089, 2946], [74, 6, 3, 4, 8050, 9873], [74, 1, 3, 4, 41291, 14109], [74, 4, 3, 4, 16699, 12295], [74, 2, 3, 4, 29103, 12328], [74, 7, 3, 4, 3854, 8389], [74, 5, 3, 4, 1060, 1492], [74, 25, 3, 4, 3198, 4747], [74, 3, 3, 4, 4885, 5190], [74, 137, 3, 4, 2291, 6565], [74, 31, 3, 4, 3202, 4596], [74, 72, 3, 4, 2136, 6122], [74, 15, 3, 4, 3888, 8028], [74, 52, 3, 4, 13880, 11275], [74, 162, 3, 4, 865, 2104], [74, 49, 3, 4, 1907, 3267], [74, 141, 3, 4, 4260, 6500], [74, 154, 3, 4, 4884, 9574], [74, 93, 3, 4, 826, 2292], [74, 19, 3, 4, 24129, 12955], [74, 12, 3, 4, 5619, 10126], [74, 20, 3, 4, 5737, 10051], [74, 16, 3, 4, 10903, 12182], [74, 139, 3, 4, 3850, 7787], [74, 17, 3, 4, 4524, 9424], [74, 90, 3, 4, 406, 766], [74, 98, 3, 3, 807, 2761], [75, 0, 11, 11, 55387, 12748], [75, 6, 11, 11, 2048, 4818], [75, 2, 11, 11, 2409, 3576], [75, 25, 11, 11, 19158, 8959], [75, 3, 11, 11, 20074, 7787], [75, 4, 10, 10, 3120, 4892], [75, 1, 9, 9, 1464, 3233], [75, 8, 8, 8, 4053, 5688], [75, 21, 11, 11, 9400, 5501], [75, 100, 11, 11, 15685, 8087], [75, 45, 10, 10, 1228, 3672], [75, 71, 10, 10, 2636, 4081], [75, 24, 9, 9, 2282, 1000], [75, 22, 9, 9, 1701, 2174], [75, 13, 8, 8, 1668, 1317], [75, 28, 8, 8, 1718, 1601], [75, 140, 7, 7, 2749, 5489], [75, 90, 7, 7, 793, 953], [75, 50, 6, 6, 1107, 2982], [75, 72, 5, 5, 384, 2884], [75, 73, 5, 5, 596, 411], [76, 0, 11, 11, 60460, 13315], [76, 1, 11, 11, 4664, 6455], [76, 25, 11, 11, 17803, 8628], [76, 3, 11, 11, 17888, 8104], [76, 6, 10, 10, 2613, 6570], [76, 4, 10, 10, 9047, 9401], [76, 2, 10, 10, 2176, 3379], [76, 8, 8, 8, 2938, 2432], [76, 7, 8, 8, 993, 1744], [76, 21, 11, 11, 9627, 6597], [76, 100, 11, 11, 15732, 7892], [76, 90, 11, 11, 3069, 1649], [76, 45, 10, 10, 1834, 5259], [76, 22, 10, 10, 1753, 2051], [76, 71, 10, 10, 7489, 8795], [76, 24, 8, 8, 1709, 745], [76, 28, 8, 8, 1445, 1229], [76, 140, 7, 7, 1913, 2256], [76, 49, 7, 7, 783, 1574], [76, 50, 7, 7, 558, 1324], [77, 0, 8, 8, 58772, 13662], [77, 6, 8, 8, 1914, 5775], [77, 1, 8, 8, 6167, 9066], [77, 25, 8, 8, 13547, 8953], [77, 3, 8, 8, 15814, 7054], [77, 4, 7, 7, 13430, 10909], [77, 2, 7, 7, 1103, 3047], [77, 8, 6, 6, 4165, 2562], [77, 7, 6, 6, 571, 1648], [77, 45, 8, 8, 1079, 4274], [77, 21, 8, 8, 7483, 4599], [77, 24, 8, 8, 2936, 1222], [77, 100, 8, 8, 11667, 8307], [77, 90, 8, 8, 4466, 5995], [77, 22, 8, 8, 1913, 1510], [77, 66, 7, 7, 893, 6457], [77, 71, 7, 7, 10675, 9775], [77, 140, 6, 6, 2100, 1617], [77, 13, 6, 6, 870, 434], [77, 28, 6, 6, 1578, 929], [77, 20, 6, 6, 1261, 3563], [77, 138, 5, 5, 732, 3055], [78, 0, 14, 14, 127977, 14028], [78, 6, 14, 14, 4383, 8553], [78, 2, 14, 14, 9543, 6881], [78, 25, 14, 14, 18808, 9343], [78, 3, 14, 14, 65648, 10822], [78, 8, 13, 13, 13679, 5874], [78, 26, 13, 13, 1935, 2611], [78, 1, 11, 11, 5134, 7249], [78, 4, 9, 9, 2858, 5635], [78, 7, 7, 7, 692, 2746], [78, 5, 7, 7, 835, 1697], [78, 45, 14, 14, 2226, 5713], [78, 21, 14, 14, 34987, 9794], [78, 24, 14, 14, 7012, 938], [78, 28, 14, 14, 3377, 3009], [78, 100, 14, 14, 13897, 8164], [78, 31, 13, 13, 3339, 1186], [78, 140, 13, 13, 8162, 4921], [78, 50, 13, 13, 2400, 3361], [78, 22, 13, 13, 6476, 6338], [78, 13, 12, 12, 4731, 5008], [78, 72, 10, 10, 1545, 5742], [78, 49, 10, 10, 1413, 2133], [78, 139, 10, 10, 918, 4635], [78, 90, 10, 10, 1605, 2804], [78, 53, 9, 9, 1077, 949], [78, 73, 8, 8, 2940, 346], [78, 71, 8, 8, 2109, 3707], [78, 150, 7, 7, 730, 1504], [78, 68, 6, 6, 2372, 5995], [78, 52, 6, 6, 548, 3759], [78, 47, 5, 5, 376, 2637], [78, 10, 5, 5, 3408, 2160], [79, 0, 12, 12, 79574, 13411], [79, 6, 12, 12, 4871, 7434], [79, 25, 12, 12, 27533, 9483], [79, 3, 12, 12, 22208, 8315], [79, 8, 11, 11, 6875, 3692], [79, 1, 11, 11, 3230, 5324], [79, 2, 10, 10, 2536, 3913], [79, 4, 9, 9, 7638, 8738], [79, 7, 7, 7, 1738, 4046], [79, 26, 6, 6, 412, 874], [79, 5, 5, 5, 622, 1365], [79, 21, 12, 12, 10301, 6708], [79, 100, 12, 12, 15757, 8156], [79, 45, 11, 11, 2829, 6093], [79, 24, 11, 11, 2905, 973], [79, 28, 11, 11, 2622, 1544], [79, 140, 10, 10, 3940, 3200], [79, 49, 10, 10, 5386, 1909], [79, 50, 10, 10, 4953, 2278], [79, 22, 9, 9, 1303, 1528], [79, 71, 9, 9, 6189, 7755], [79, 13, 8, 8, 1946, 2961], [79, 90, 7, 7, 1587, 1749], [79, 31, 6, 6, 730, 852], [79, 73, 6, 6, 1652, 627], [79, 10, 5, 5, 659, 1248], [80, 0, 13, 13, 101158, 13842], [80, 8, 13, 13, 8723, 5712], [80, 6, 13, 13, 6523, 8721], [80, 25, 13, 13, 35048, 9715], [80, 3, 13, 13, 28014, 9215], [80, 4, 12, 12, 10023, 8607], [80, 2, 12, 12, 3875, 5233], [80, 7, 12, 12, 2817, 3826], [80, 1, 11, 11, 3752, 6994], [80, 26, 8, 8, 605, 925], [80, 21, 13, 13, 12560, 6808], [80, 24, 13, 13, 3908, 1150], [80, 100, 13, 13, 15546, 7032], [80, 49, 13, 13, 10296, 6295], [80, 45, 12, 12, 3883, 7030], [80, 140, 12, 12, 4557, 4612], [80, 13, 12, 12, 4136, 4746], [80, 50, 12, 12, 7141, 3403], [80, 71, 12, 12, 7237, 7155], [80, 28, 11, 11, 2586, 2362], [80, 73, 10, 10, 2391, 785], [80, 31, 9, 9, 1321, 890], [80, 47, 8, 8, 1051, 3572], [80, 90, 8, 8, 1785, 1808], [80, 22, 8, 8, 841, 1150], [80, 141, 7, 7, 790, 2095], [80, 139, 7, 7, 565, 3455], [80, 46, 6, 6, 968, 3633], [80, 66, 6, 6, 949, 7430], [80, 101, 6, 6, 831, 2873], [80, 53, 5, 5, 374, 480], [80, 10, 5, 5, 1111, 2634], [81, 0, 10, 10, 67983, 13268], [81, 6, 10, 10, 4352, 7943], [81, 4, 10, 10, 11608, 8934], [81, 25, 10, 10, 22235, 9030], [81, 3, 10, 10, 18093, 8242], [81, 1, 9, 9, 3087, 5700], [81, 2, 9, 9, 2534, 3600], [81, 8, 7, 7, 2181, 2343], [81, 7, 6, 6, 1114, 3228], [81, 45, 10, 10, 3070, 6921], [81, 21, 10, 10, 8872, 6367], [81, 100, 10, 10, 13063, 7250], [81, 24, 9, 9, 2531, 880], [81, 49, 9, 9, 4887, 4002], [81, 71, 9, 9, 8960, 8546], [81, 90, 8, 8, 1702, 1233], [81, 22, 8, 8, 1005, 1179], [81, 140, 7, 7, 1275, 1890], [81, 28, 7, 7, 1093, 1366], [81, 50, 7, 7, 2525, 1696], [81, 13, 6, 6, 2106, 4786], [81, 20, 6, 6, 784, 1487], [82, 0, 12, 3, 42790, 12029], [82, 3, 12, 3, 36700, 11200], [82, 24, 12, 3, 5251, 5061], [82, 28, 12, 3, 8587, 8636], [82, 29, 12, 3, 16070, 10171], [83, 0, 12, 13, 106515, 12496], [83, 2, 12, 13, 39133, 10726], [83, 5, 12, 13, 14479, 8245], [83, 3, 12, 13, 41665, 10453], [83, 8, 11, 13, 8979, 7621], [83, 25, 8, 5, 478, 2789], [83, 80, 6, 7, 1042, 539], [83, 24, 12, 13, 3846, 3970], [83, 32, 12, 13, 8607, 8574], [83, 27, 12, 13, 9812, 7262], [83, 9, 12, 13, 10480, 7583], [83, 28, 12, 13, 3802, 4993], [83, 10, 12, 13, 8490, 7188], [83, 18, 12, 13, 20573, 9678], [83, 33, 11, 13, 3429, 3771], [83, 72, 11, 13, 1446, 5396], [83, 30, 12, 12, 3173, 6637], [83, 29, 12, 12, 10377, 8176], [83, 13, 12, 11, 1716, 3125], [83, 34, 11, 12, 3104, 6026], [83, 37, 9, 13, 3665, 4807], [83, 39, 10, 11, 1133, 2462], [83, 31, 10, 9, 1212, 1872], [83, 35, 9, 10, 1168, 1271], [83, 87, 8, 9, 2068, 3132], [83, 41, 4, 10, 1458, 2670], [83, 103, 4, 6, 305, 2246], [83, 73, 4, 5, 437, 953], [83, 163, 5, 4, 221, 2267], [84, 0, 13, 13, 108517, 12371], [84, 8, 13, 13, 8573, 7190], [84, 2, 13, 13, 33249, 10555], [84, 5, 13, 13, 19627, 8868], [84, 3, 13, 13, 45046, 10428], [84, 80, 8, 7, 848, 681], [84, 25, 5, 5, 431, 3321], [84, 33, 13, 13, 2557, 3595], [84, 32, 13, 13, 7243, 8299], [84, 27, 13, 13, 11417, 7701], [84, 9, 13, 13, 14164, 7680], [84, 37, 13, 13, 3978, 4666], [84, 10, 13, 13, 9716, 7141], [84, 28, 12, 13, 3957, 5242], [84, 29, 13, 12, 9002, 7916], [84, 18, 12, 13, 15907, 9350], [84, 24, 11, 13, 3622, 3812], [84, 72, 11, 13, 1298, 5391], [84, 30, 12, 12, 2697, 6581], [84, 34, 11, 12, 2479, 5558], [84, 87, 13, 9, 4693, 4675], [84, 35, 12, 10, 1891, 1321], [84, 13, 10, 11, 1400, 2902], [84, 39, 9, 11, 1354, 2480], [84, 31, 7, 9, 870, 1830], [84, 41, 6, 10, 1578, 2312], [84, 141, 5, 6, 2493, 5731], [84, 103, 4, 6, 311, 2232], [84, 73, 3, 5, 427, 1146], [84, 163, 3, 4, 181, 2501], [85, 0, 13, 12, 110668, 12607], [85, 2, 13, 12, 43588, 10898], [85, 5, 13, 12, 17846, 8561], [85, 3, 13, 12, 37631, 10167], [85, 8, 13, 11, 8988, 7584], [85, 80, 8, 6, 1498, 972], [85, 25, 5, 8, 451, 3415], [85, 32, 13, 12, 8518, 8707], [85, 27, 13, 12, 10811, 7700], [85, 9, 13, 12, 11518, 7057], [85, 10, 13, 12, 7070, 6662], [85, 29, 13, 12, 9199, 7895], [85, 33, 13, 11, 3524, 3279], [85, 30, 12, 12, 3376, 7419], [85, 28, 12, 12, 3863, 5023], [85, 18, 12, 12, 23392, 9839], [85, 24, 11, 12, 2818, 3359], [85, 72, 11, 11, 1344, 5499], [85, 13, 10, 12, 1378, 3055], [85, 34, 11, 11, 3379, 6213], [85, 37, 13, 9, 4029, 5245], [85, 87, 13, 8, 4011, 4544], [85, 35, 12, 9, 1641, 1206], [85, 39, 9, 10, 1153, 2352], [85, 31, 7, 10, 888, 2273], [85, 83, 8, 4, 978, 554], [85, 41, 6, 4, 492, 1772], [85, 163, 3, 5, 202, 2541], [85, 103, 4, 4, 250, 2421], [85, 73, 3, 4, 334, 1090], [86, 0, 18, 18, 87493, 13002], [86, 1, 17, 17, 50002, 9583], [86, 26, 12, 12, 10099, 8281], [86, 3, 12, 12, 13016, 8223], [86, 91, 9, 9, 2393, 8153], [86, 90, 16, 16, 5105, 2269], [86, 53, 12, 12, 10029, 8268], [86, 170, 12, 12, 32091, 9957], [86, 29, 7, 7, 2151, 4448], [86, 93, 5, 5, 693, 2739], [87, 0, 9, 9, 56927, 13531], [87, 1, 9, 9, 32160, 10539], [87, 3, 9, 9, 11949, 7101], [87, 26, 6, 6, 5431, 8995], [87, 91, 6, 6, 1931, 7824], [87, 170, 9, 9, 26673, 9601], [87, 90, 8, 8, 3443, 3864], [87, 53, 6, 6, 5406, 8962], [88, 0, 5, 5, 18106, 13601], [88, 6, 5, 5, 551, 3794], [88, 1, 5, 5, 9620, 11578], [88, 4, 5, 5, 3541, 9648], [88, 7, 5, 5, 1854, 7045], [88, 3, 5, 5, 854, 1955], [88, 96, 5, 5, 5265, 10262], [88, 20, 5, 5, 3025, 9325], [89, 0, 10, 10, 33928, 13276], [89, 1, 10, 10, 16204, 11308], [89, 4, 10, 10, 7533, 9882], [89, 2, 10, 10, 1866, 3437], [89, 7, 10, 10, 3754, 6910], [89, 3, 10, 10, 1715, 2042], [89, 6, 9, 9, 1031, 4947], [89, 96, 10, 10, 7626, 9066], [89, 93, 10, 10, 5244, 9428], [89, 20, 10, 10, 6532, 9108], [89, 90, 10, 10, 1657, 2348], [89, 95, 9, 9, 2447, 5305], [89, 94, 8, 8, 775, 5067], [89, 21, 7, 7, 760, 1424], [89, 52, 7, 7, 567, 1517], [89, 154, 6, 6, 644, 3849], [89, 157, 5, 5, 397, 3127], [90, 0, 5, 5, 16128, 13507], [90, 4, 5, 5, 5613, 10991], [90, 3, 5, 5, 1178, 2929], [90, 6, 5, 4, 2736, 8627], [90, 7, 5, 4, 3903, 10356], [90, 1, 4, 3, 835, 6636], [90, 44, 3, 3, 402, 650], [90, 2, 3, 3, 764, 5284], [90, 20, 5, 5, 4234, 10114], [90, 21, 4, 5, 628, 1517], [90, 102, 4, 4, 1139, 4334], [90, 98, 5, 3, 871, 6265], [90, 154, 4, 4, 1241, 7728], [90, 95, 5, 3, 1614, 6600], [90, 47, 4, 3, 532, 3308], [90, 92, 3, 3, 425, 3234], [90, 48, 3, 3, 375, 619], [91, 0, 3, 3, 12820, 10581], [91, 3, 3, 3, 11526, 9883], [91, 21, 3, 3, 4233, 7737], [91, 28, 3, 3, 829, 3546], [92, 0, 5, 5, 40942, 12399], [92, 8, 5, 5, 6427, 6725], [92, 2, 5, 5, 11373, 10774], [92, 5, 5, 5, 3827, 7190], [92, 80, 5, 5, 4722, 3024], [92, 3, 5, 5, 12031, 9429], [92, 24, 5, 5, 4051, 5049], [92, 9, 5, 5, 1866, 5145], [92, 87, 5, 5, 2076, 5897], [92, 10, 5, 5, 3104, 6356], [93, 0, 3, 5, 100649, 15633], [93, 6, 3, 5, 8260, 11067], [93, 1, 3, 5, 32825, 13785], [93, 4, 3, 5, 7178, 9593], [93, 2, 3, 5, 43468, 13143], [93, 7, 3, 3, 4604, 8236], [93, 15, 3, 5, 38522, 12720], [93, 19, 3, 5, 5309, 11438], [93, 20, 3, 5, 1988, 6937], [93, 16, 3, 5, 3099, 10078], [93, 139, 3, 5, 3755, 9798], [93, 17, 3, 5, 18106, 12688], [93, 31, 3, 4, 650, 1894], [93, 144, 3, 4, 5624, 10936], [93, 92, 3, 4, 2423, 4133], [93, 171, 3, 4, 1249, 9128], [93, 137, 3, 3, 3894, 7598], [93, 12, 3, 3, 4188, 10354], [94, 0, 19, 4, 48743, 12757], [94, 2, 19, 4, 31179, 10828], [94, 52, 19, 4, 16906, 9746], [94, 164, 17, 4, 3975, 5581], [94, 31, 12, 4, 4523, 1429], [95, 0, 4, 4, 15120, 10777], [95, 2, 4, 4, 10532, 10221], [95, 31, 4, 4, 624, 1422], [95, 164, 4, 4, 1150, 3485], [95, 52, 4, 4, 7991, 9620], [96, 0, 4, 19, 53563, 12994], [96, 2, 4, 19, 31461, 10936], [96, 4, 3, 8, 15802, 12349], [96, 52, 4, 19, 16675, 9667], [96, 164, 4, 17, 3969, 6527], [96, 141, 3, 17, 3088, 5350], [96, 31, 4, 12, 4553, 1556], [96, 172, 3, 8, 4790, 9793], [96, 169, 3, 8, 8905, 11294], [97, 0, 27, 4, 41891, 16136], [97, 132, 27, 3, 30869, 15745], [97, 6, 23, 4, 5371, 8578], [97, 3, 14, 3, 1967, 6257], [97, 2, 13, 3, 1041, 4442], [97, 173, 27, 3, 30760, 15688], [97, 174, 23, 4, 5285, 8535], [97, 69, 6, 3, 523, 3495], [98, 0, 4, 4, 8885, 14694], [98, 6, 4, 4, 1750, 7215], [98, 132, 4, 3, 5636, 13939], [98, 174, 4, 4, 1709, 7203], [98, 173, 4, 3, 5590, 13873], [99, 0, 4, 27, 41792, 16210], [99, 132, 4, 27, 32445, 15421], [99, 6, 4, 23, 4365, 8520], [99, 173, 4, 27, 32368, 15417], [99, 174, 4, 23, 4260, 8533], [100, 0, 7, 5, 92192, 12816], [100, 8, 7, 5, 12578, 9658], [100, 2, 7, 5, 21495, 11105], [100, 5, 7, 5, 13639, 9737], [100, 25, 7, 5, 1165, 7550], [100, 80, 7, 5, 4484, 1747], [100, 3, 7, 5, 38010, 11319], [100, 32, 7, 5, 3469, 8371], [100, 27, 7, 5, 9782, 8863], [100, 30, 7, 5, 1414, 8493], [100, 9, 7, 5, 2973, 8009], [100, 86, 7, 5, 1398, 1223], [100, 10, 7, 5, 13015, 9533], [100, 29, 7, 5, 4887, 8734], [100, 83, 7, 5, 3086, 909], [100, 39, 7, 5, 1935, 6770], [100, 33, 6, 5, 4352, 8642], [100, 24, 6, 5, 6748, 8285], [100, 87, 6, 5, 1022, 4192], [100, 37, 6, 5, 4832, 7634], [100, 18, 6, 5, 12917, 9915], [100, 13, 5, 5, 560, 3781], [100, 28, 5, 5, 1636, 7359], [100, 34, 5, 5, 2659, 7531], [100, 103, 5, 5, 674, 5951], [100, 31, 5, 4, 398, 1059], [100, 73, 4, 5, 1152, 4763], [100, 36, 6, 3, 1518, 7153], [100, 40, 6, 3, 763, 8266], [100, 35, 4, 4, 727, 2181], [100, 41, 3, 5, 1076, 6795], [100, 72, 3, 4, 453, 6719], [101, 0, 21, 11, 171872, 14998], [101, 3, 21, 11, 85283, 12888], [101, 1, 21, 10, 32589, 12108], [101, 7, 20, 11, 4643, 5493], [101, 25, 21, 10, 33870, 10814], [101, 2, 20, 10, 2754, 4502], [101, 4, 19, 9, 3674, 4857], [101, 6, 18, 9, 1782, 2635], [101, 55, 18, 6, 1133, 2256], [101, 8, 16, 5, 3926, 3474], [101, 5, 9, 3, 406, 934], [101, 10, 21, 11, 56809, 12222], [101, 100, 21, 10, 30866, 10120], [101, 24, 20, 9, 5276, 1396], [101, 101, 19, 10, 3479, 4874], [101, 22, 20, 8, 6291, 5159], [101, 71, 19, 9, 2939, 4337], [101, 21, 18, 9, 5052, 3333], [101, 9, 19, 8, 2557, 2750], [101, 68, 18, 8, 21538, 10335], [101, 13, 18, 7, 3176, 3820], [101, 70, 17, 8, 3509, 4591], [101, 62, 18, 6, 1133, 2256], [101, 130, 11, 9, 884, 1708], [101, 33, 16, 4, 1930, 2238], [101, 36, 14, 5, 1506, 3751], [101, 28, 13, 5, 1454, 1582], [101, 29, 11, 7, 1569, 1454], [101, 14, 12, 6, 838, 4572], [101, 31, 12, 4, 584, 418], [101, 17, 10, 3, 2764, 2927], [101, 18, 10, 3, 593, 3642], [101, 92, 8, 4, 397, 1571], [101, 90, 8, 3, 2077, 1008], [101, 59, 5, 3, 313, 3122], [101, 23, 4, 3, 1077, 3205], [101, 40, 3, 3, 372, 4102], [102, 0, 4, 4, 78548, 16510], [102, 8, 4, 4, 10372, 11931], [102, 2, 4, 4, 13098, 13322], [102, 5, 4, 4, 1037, 7199], [102, 80, 4, 4, 2829, 2959], [102, 3, 4, 4, 50157, 14903], [102, 33, 4, 4, 2891, 9718], [102, 9, 4, 4, 17638, 12555], [102, 13, 4, 4, 1622, 8521], [102, 86, 4, 4, 1488, 2613], [102, 37, 4, 4, 6704, 10648], [102, 10, 4, 4, 26920, 13510], [102, 29, 4, 4, 1873, 8863], [102, 83, 4, 4, 1341, 1227], [102, 18, 4, 4, 11269, 12762], [102, 30, 4, 3, 934, 10498], [102, 28, 4, 3, 575, 4832], [102, 78, 4, 3, 627, 7216], [102, 103, 4, 3, 685, 7766], [103, 0, 3, 3, 66498, 15066], [103, 3, 3, 3, 66191, 15026], [103, 24, 3, 3, 5099, 7322], [103, 9, 3, 3, 56327, 14710], [103, 10, 3, 3, 3750, 10361], [103, 41, 3, 3, 447, 3705], [104, 0, 6, 8, 16520, 10988], [104, 2, 6, 8, 12399, 10499], [104, 3, 5, 5, 3121, 4970], [104, 80, 4, 5, 363, 638], [104, 32, 6, 8, 1819, 6549], [104, 175, 6, 8, 6918, 9510], [104, 34, 4, 5, 2219, 6639], [104, 176, 4, 4, 2241, 3472], [104, 72, 3, 4, 365, 5737], [104, 29, 3, 4, 356, 1779], [104, 83, 4, 3, 209, 362], [105, 0, 6, 8, 15889, 10887], [105, 2, 6, 8, 13945, 10387], [105, 3, 5, 5, 862, 3173], [105, 80, 4, 5, 371, 599], [105, 175, 6, 8, 10606, 9563], [105, 32, 5, 8, 1508, 6842], [105, 34, 6, 5, 1304, 6669], [105, 83, 3, 3, 196, 331], [106, 0, 6, 6, 19639, 11005], [106, 2, 6, 6, 15786, 10440], [106, 3, 5, 5, 2827, 3054], [106, 80, 4, 4, 330, 592], [106, 175, 6, 6, 10258, 10048], [106, 32, 5, 6, 1707, 6457], [106, 34, 6, 4, 2447, 7412], [106, 83, 3, 4, 205, 306], [107, 0, 4, 4, 30563, 12590], [107, 8, 4, 4, 2920, 8389], [107, 5, 4, 4, 6237, 9128], [107, 3, 4, 4, 19959, 11264], [107, 25, 4, 3, 286, 4206], [107, 177, 4, 4, 1124, 3859], [107, 9, 4, 4, 2418, 7796], [107, 28, 4, 4, 2444, 6835], [107, 10, 4, 4, 4496, 8017], [107, 21, 3, 4, 2194, 7142], [107, 24, 3, 4, 6837, 8364], [107, 41, 4, 3, 606, 2225], [107, 103, 3, 4, 239, 3129], [107, 163, 3, 3, 237, 3220], [108, 0, 8, 4, 47374, 13481], [108, 8, 8, 4, 7698, 10294], [108, 5, 8, 4, 7333, 9016], [108, 3, 8, 4, 30556, 11907], [108, 2, 4, 4, 743, 6090], [108, 25, 3, 3, 287, 3684], [108, 177, 8, 4, 1772, 3701], [108, 9, 8, 4, 3846, 7849], [108, 10, 8, 4, 9731, 10113], [108, 103, 8, 4, 523, 4992], [108, 28, 7, 4, 2669, 5886], [108, 21, 6, 4, 2700, 7292], [108, 24, 6, 4, 8279, 8119], [108, 87, 5, 4, 3173, 2913], [108, 165, 4, 4, 1338, 2475], [108, 73, 3, 3, 234, 536], [108, 163, 3, 3, 272, 3338], [108, 41, 3, 3, 577, 2963], [109, 0, 8, 4, 42549, 13583], [109, 8, 8, 4, 9890, 10593], [109, 5, 8, 4, 4406, 7996], [109, 3, 8, 4, 26649, 12124], [109, 25, 3, 4, 297, 4337], [109, 80, 4, 3, 343, 517], [109, 33, 8, 4, 4941, 9175], [109, 177, 8, 4, 2544, 5535], [109, 9, 8, 4, 5262, 9371], [109, 37, 8, 4, 3960, 8328], [109, 10, 8, 4, 12979, 10910], [109, 29, 8, 4, 2422, 5799], [109, 28, 7, 4, 997, 4920], [109, 103, 8, 3, 524, 5790], [109, 21, 6, 3, 1274, 6204], [109, 24, 6, 3, 2420, 5283], [109, 78, 5, 3, 307, 3498], [109, 39, 4, 4, 585, 3007], [109, 41, 3, 4, 419, 2209], [109, 163, 3, 3, 241, 3960], [110, 0, 3, 3, 43878, 14009], [110, 2, 3, 3, 10637, 11364], [110, 5, 3, 3, 3949, 9614], [110, 25, 3, 3, 565, 8661], [110, 80, 3, 3, 601, 1038], [110, 3, 3, 3, 20364, 12057], [110, 24, 3, 3, 1370, 6559], [110, 177, 3, 3, 1760, 8059], [110, 9, 3, 3, 8730, 10599], [110, 178, 3, 3, 1856, 7878], [110, 83, 3, 3, 410, 519], [110, 18, 3, 3, 6365, 9763], [111, 0, 5, 5, 8824, 8614], [111, 3, 5, 5, 8741, 8430], [111, 21, 5, 5, 5312, 7588], [111, 13, 5, 5, 1037, 2373], [111, 28, 5, 5, 1144, 2807], [111, 24, 4, 5, 420, 653], [112, 0, 6, 5, 10277, 8886], [112, 3, 6, 5, 10178, 8658], [112, 21, 6, 5, 6287, 7705], [112, 13, 6, 5, 725, 2088], [112, 28, 6, 5, 1535, 3734], [112, 24, 5, 5, 541, 624], [112, 29, 5, 3, 281, 1147], [112, 22, 3, 5, 399, 2195], [113, 0, 6, 5, 9357, 9062], [113, 3, 6, 5, 9259, 8828], [113, 21, 6, 5, 5703, 7599], [113, 13, 6, 5, 1048, 2828], [113, 28, 6, 5, 1187, 3006], [113, 24, 5, 4, 503, 687], [114, 0, 5, 5, 67377, 12105], [114, 2, 5, 5, 7790, 9004], [114, 5, 5, 5, 36610, 10221], [114, 3, 5, 5, 1166, 3671], [114, 8, 5, 4, 19289, 9809], [114, 87, 5, 5, 14632, 4254], [114, 24, 5, 4, 415, 1409], [114, 32, 5, 4, 2179, 6296], [114, 27, 5, 4, 16671, 8667], [114, 179, 5, 4, 3287, 4906], [114, 39, 5, 4, 1853, 4441], [114, 33, 5, 3, 5167, 7987], [114, 73, 4, 4, 1043, 2009], [114, 18, 5, 3, 2006, 6001], [114, 103, 4, 3, 2260, 7943], [115, 0, 5, 5, 35645, 12205], [115, 5, 5, 5, 7594, 8464], [115, 3, 5, 5, 4356, 6393], [115, 26, 4, 5, 2172, 7077], [115, 2, 4, 5, 10679, 7476], [115, 150, 5, 5, 4961, 7333], [115, 53, 4, 5, 1215, 5250], [115, 72, 4, 5, 8113, 3819], [115, 141, 4, 5, 2051, 4016], [115, 22, 4, 4, 1607, 4766], [116, 0, 5, 3, 130290, 13600], [116, 8, 5, 3, 8904, 9481], [116, 75, 5, 3, 930, 2288], [116, 2, 5, 3, 23944, 11456], [116, 5, 5, 3, 23156, 9992], [116, 133, 5, 3, 2658, 4037], [116, 25, 5, 3, 763, 6555], [116, 80, 5, 3, 681, 1065], [116, 3, 5, 3, 68414, 12040], [116, 33, 5, 3, 2454, 7292], [116, 180, 5, 3, 533, 2312], [116, 31, 5, 3, 1306, 2500], [116, 24, 5, 3, 17143, 9759], [116, 32, 5, 3, 2958, 8597], [116, 72, 5, 3, 826, 6417], [116, 27, 5, 3, 8890, 9080], [116, 30, 5, 3, 2666, 9159], [116, 9, 5, 3, 18851, 9558], [116, 87, 5, 3, 6415, 8376], [116, 13, 5, 3, 1405, 4717], [116, 28, 5, 3, 4087, 7486], [116, 34, 5, 3, 3575, 9263], [116, 42, 5, 3, 825, 2099], [116, 181, 5, 3, 2759, 6540], [116, 182, 5, 3, 10861, 10032], [116, 29, 5, 3, 10124, 9645], [116, 79, 5, 3, 925, 2280], [116, 41, 5, 3, 4148, 7857], [116, 103, 5, 3, 820, 4395], [116, 43, 5, 3, 1054, 1393], [116, 18, 5, 3, 12333, 10581], [116, 39, 5, 3, 1040, 4039], [116, 183, 4, 3, 887, 981], [116, 35, 4, 3, 6706, 5192], [116, 38, 4, 3, 447, 3789], [116, 163, 4, 3, 311, 3218], [116, 36, 4, 3, 248, 3559], [116, 83, 4, 3, 368, 414], [116, 86, 3, 3, 262, 895], [116, 40, 3, 3, 272, 4554], [117, 0, 4, 3, 15947, 12876], [117, 8, 4, 3, 3130, 10294], [117, 1, 4, 3, 3872, 10065], [117, 3, 4, 3, 4983, 9837], [117, 42, 4, 3, 4197, 9461], [117, 184, 4, 3, 2532, 9898], [117, 185, 4, 3, 2970, 9199], [118, 0, 11, 7, 62018, 11978], [118, 1, 11, 7, 11330, 6651], [118, 2, 11, 7, 20024, 8277], [118, 3, 10, 7, 19449, 6935], [118, 5, 9, 7, 7584, 5754], [118, 25, 5, 7, 563, 639], [118, 8, 4, 7, 859, 748], [118, 26, 5, 5, 622, 905], [118, 4, 4, 4, 380, 817], [118, 141, 11, 7, 4560, 3121], [118, 17, 11, 7, 9648, 5142], [118, 72, 9, 7, 1298, 1864], [118, 15, 10, 6, 9843, 6651], [118, 179, 8, 7, 3896, 2843], [118, 21, 7, 7, 5159, 1821], [118, 24, 7, 7, 2154, 929], [118, 177, 7, 7, 1700, 873], [118, 9, 7, 7, 2872, 2175], [118, 52, 8, 6, 1541, 1900], [118, 150, 6, 7, 1177, 723], [118, 28, 6, 7, 2467, 1479], [118, 186, 6, 7, 546, 1083], [118, 19, 6, 6, 638, 717], [118, 32, 6, 5, 678, 1229], [118, 152, 5, 6, 625, 750], [118, 38, 4, 7, 3342, 2398], [118, 29, 5, 5, 1069, 754], [118, 31, 6, 3, 509, 708], [118, 30, 3, 5, 315, 1420], [118, 13, 3, 3, 742, 613], [119, 0, 3, 3, 54432, 11905], [119, 2, 3, 3, 11247, 10906], [119, 133, 3, 3, 31823, 10358], [119, 3, 3, 3, 6697, 8676], [119, 134, 3, 3, 13523, 7688], [119, 175, 3, 3, 6208, 10283], [120, 0, 5, 5, 33789, 10024], [120, 65, 5, 5, 1206, 1942], [120, 5, 5, 5, 6467, 6828], [120, 3, 5, 5, 26080, 9637], [120, 21, 5, 5, 6894, 7300], [120, 24, 5, 5, 6683, 5571], [120, 150, 5, 5, 4392, 6269], [120, 13, 5, 5, 3356, 5085], [120, 28, 5, 5, 2857, 3639], [120, 187, 5, 5, 1182, 1932], [120, 29, 5, 5, 669, 913], [120, 22, 5, 5, 3761, 6470], [121, 0, 5, 5, 73469, 15737], [121, 26, 5, 5, 3214, 7063], [121, 6, 5, 5, 1615, 5980], [121, 1, 5, 5, 30253, 13948], [121, 4, 5, 5, 16994, 13075], [121, 44, 5, 5, 1584, 1260], [121, 91, 5, 5, 2317, 7559], [121, 2, 5, 5, 7644, 9277], [121, 7, 5, 5, 6642, 9414], [121, 3, 5, 5, 2665, 4934], [121, 92, 5, 5, 838, 3253], [121, 51, 5, 5, 2162, 5674], [121, 48, 5, 5, 1580, 1256], [121, 164, 5, 5, 3862, 7355], [121, 188, 5, 5, 2123, 7157], [121, 52, 5, 5, 2580, 6160], [121, 47, 5, 5, 462, 2209], [121, 98, 5, 5, 1760, 3690], [121, 154, 5, 5, 7694, 10702], [121, 93, 5, 5, 11771, 12281], [121, 94, 5, 5, 4739, 10724], [121, 95, 5, 5, 3282, 6151], [121, 20, 5, 5, 8644, 11942], [122, 0, 5, 5, 63953, 15714], [122, 26, 5, 5, 4030, 7644], [122, 6, 5, 5, 1821, 6494], [122, 1, 5, 5, 26028, 13895], [122, 4, 5, 5, 12340, 12519], [122, 44, 5, 5, 2370, 1313], [122, 91, 5, 5, 1264, 6206], [122, 2, 5, 5, 7574, 9293], [122, 7, 5, 5, 6055, 9176], [122, 3, 5, 5, 1934, 3844], [122, 92, 5, 5, 1000, 4190], [122, 21, 5, 5, 1250, 2762], [122, 51, 5, 5, 2640, 6296], [122, 48, 5, 5, 2367, 1306], [122, 164, 5, 5, 4036, 7724], [122, 188, 5, 5, 1094, 5191], [122, 52, 5, 5, 2207, 5481], [122, 98, 5, 5, 1889, 3980], [122, 154, 5, 5, 5470, 10062], [122, 157, 5, 5, 1314, 4991], [122, 93, 5, 5, 15593, 12624], [122, 94, 5, 5, 6238, 12301], [122, 95, 5, 5, 1979, 5069], [122, 20, 5, 5, 6207, 10940], [123, 0, 5, 5, 61633, 15578], [123, 26, 5, 5, 4750, 8270], [123, 6, 5, 5, 1849, 6589], [123, 1, 5, 5, 22458, 13698], [123, 4, 5, 5, 11904, 12522], [123, 44, 5, 5, 1761, 1120], [123, 91, 5, 5, 1153, 6858], [123, 2, 5, 5, 8226, 9578], [123, 7, 5, 5, 5810, 9207], [123, 3, 5, 5, 2985, 4600], [123, 92, 5, 5, 989, 4135], [123, 21, 5, 5, 1873, 2561], [123, 53, 5, 5, 1041, 3675], [123, 51, 5, 5, 2991, 6682], [123, 48, 5, 5, 1760, 1127], [123, 164, 5, 5, 4374, 7695], [123, 188, 5, 5, 984, 5913], [123, 52, 5, 5, 2359, 5997], [123, 47, 5, 5, 526, 2377], [123, 98, 5, 5, 1409, 3641], [123, 141, 5, 5, 1112, 2365], [123, 154, 5, 5, 4668, 8989], [123, 157, 5, 5, 1643, 5064], [123, 93, 5, 5, 14275, 12387], [123, 94, 5, 5, 6852, 12282], [123, 95, 5, 5, 1839, 4670], [123, 20, 5, 5, 6528, 11194], [124, 0, 5, 4, 18451, 11745], [124, 2, 5, 4, 1165, 6194], [124, 5, 5, 4, 1157, 3578], [124, 25, 5, 4, 3241, 6674], [124, 3, 5, 4, 6696, 7936], [124, 8, 4, 4, 1048, 2333], [124, 133, 4, 4, 2863, 1793], [124, 28, 5, 4, 1653, 4121], [124, 21, 5, 3, 2137, 5255], [124, 189, 4, 3, 381, 1480], [124, 176, 4, 3, 772, 1814], [124, 150, 3, 3, 287, 1522], [124, 163, 3, 3, 248, 2178], [124, 182, 3, 3, 263, 1108], [125, 0, 12, 3, 87474, 15798], [125, 6, 12, 3, 3751, 8871], [125, 1, 12, 3, 19291, 11058], [125, 4, 12, 3, 29357, 13789], [125, 7, 12, 3, 5627, 8248], [125, 26, 11, 3, 2825, 7127], [125, 2, 11, 3, 8459, 9803], [125, 3, 11, 3, 13154, 8331], [125, 5, 9, 3, 1151, 2818], [125, 190, 12, 3, 20507, 12853], [125, 93, 12, 3, 13652, 9877], [125, 20, 12, 3, 8251, 10557], [125, 92, 11, 3, 2792, 7472], [125, 21, 11, 3, 8570, 7165], [125, 164, 11, 3, 6928, 9364], [125, 98, 11, 3, 3126, 6741], [125, 101, 11, 3, 2098, 4988], [125, 53, 9, 3, 1865, 5748], [125, 150, 9, 3, 908, 2204], [125, 47, 9, 3, 618, 4927], [125, 138, 9, 3, 574, 5138], [125, 51, 8, 3, 634, 3199], [125, 52, 7, 3, 583, 2917], [125, 13, 7, 3, 964, 2011], [125, 24, 6, 3, 439, 590], [125, 28, 6, 3, 1452, 3181], [125, 29, 3, 3, 454, 1747], [126, 0, 4, 5, 33135, 11756], [126, 2, 4, 5, 17843, 10451], [126, 5, 4, 5, 2891, 6777], [126, 3, 4, 5, 6721, 8473], [126, 25, 3, 4, 701, 7423], [126, 80, 3, 4, 2368, 1507], [126, 8, 3, 3, 725, 4652], [126, 191, 4, 5, 2279, 6328], [126, 29, 4, 5, 2103, 6914], [126, 18, 4, 5, 13638, 9921], [126, 24, 3, 5, 1440, 3000], [126, 32, 3, 5, 2179, 7601], [126, 28, 3, 4, 578, 3574], [126, 86, 3, 3, 666, 1051], [126, 83, 3, 3, 1674, 660], [127, 0, 5, 5, 49939, 12874], [127, 2, 5, 5, 22466, 11272], [128, 0, 5, 3, 35255, 13108], [128, 26, 5, 3, 5910, 10161], [128, 44, 5, 3, 1964, 5173], [128, 2, 5, 3, 2846, 9012], [128, 5, 5, 3, 1224, 4616], [128, 3, 5, 3, 23033, 11575], [128, 21, 5, 3, 11095, 10591], [128, 53, 5, 3, 5168, 9895], [128, 24, 5, 3, 1616, 4110], [128, 48, 5, 3, 1657, 4616], [128, 13, 5, 3, 3380, 6839], [128, 28, 5, 3, 1484, 6065], [128, 141, 5, 3, 1377, 7209], [128, 51, 4, 3, 466, 3197], [128, 72, 4, 3, 1163, 6602], [128, 29, 4, 3, 3196, 7882], [128, 22, 4, 3, 1624, 4977], [128, 150, 3, 3, 665, 4538], [129, 0, 6, 3, 40618, 12948], [129, 26, 6, 3, 6281, 9778], [129, 44, 6, 3, 1867, 3770], [129, 2, 6, 3, 3073, 8515], [129, 5, 6, 3, 1023, 4659], [129, 3, 6, 3, 28153, 11606], [129, 21, 6, 3, 13355, 10668], [129, 53, 6, 3, 5579, 9557], [129, 24, 6, 3, 1765, 4115], [129, 48, 6, 3, 1509, 2678], [129, 72, 6, 3, 1237, 5480], [129, 13, 6, 3, 5411, 9211], [129, 28, 6, 3, 1797, 6177], [129, 141, 6, 3, 1523, 7629], [129, 29, 6, 3, 4146, 8143], [129, 150, 5, 3, 497, 2295], [129, 22, 5, 3, 930, 4368], [129, 51, 4, 3, 395, 3330], [130, 0, 9, 6, 23850, 12233], [130, 2, 9, 6, 4456, 10047], [130, 3, 9, 6, 11339, 10445], [130, 8, 7, 6, 1073, 4949], [130, 5, 5, 5, 1495, 7124], [130, 133, 5, 5, 4908, 3834], [130, 10, 9, 6, 4606, 8390], [130, 18, 9, 6, 3190, 9425], [130, 9, 9, 5, 1601, 7706], [130, 37, 7, 6, 664, 3294], [130, 29, 6, 5, 2100, 8074], [130, 24, 5, 5, 1285, 5267], [130, 177, 5, 5, 1153, 6229], [130, 135, 5, 5, 4730, 3868], [130, 28, 5, 5, 652, 3670], [130, 41, 5, 5, 421, 2809]]];
  const rows = packed.map(([ci, pi, n1, n2, profiles, tested]) => {
    const [index, cid, a, b, tissue, site, mode, paired, dx, disease, basis, category] = contrasts[ci];
    const [id, project, source] = projects[index],
      [cluster, level, label] = populations[pi];
    const key = cid + '__' + cluster,
      lineage = level === 'all' ? '' : cluster.split('.')[0];
    return {
      key,
      id,
      project,
      source,
      cid,
      a,
      b,
      tissue,
      site,
      mode,
      paired,
      dx,
      disease,
      basis,
      category,
      cluster,
      lineage,
      level,
      label,
      n1,
      n2,
      profiles,
      tested,
      min: Math.min(n1, n2),
      donors: paired ? n1 : n1 + n2
    };
  });
  const catalog = new Map(rows.map(r => [r.key, r]));
  // The study source key is coarser than a model or a project.
  const [terms266, indices266] = [[["age, sex", "intercept,case,sex,age"], ["age", "intercept,case,age"], ["age, sex, sex missingness", "intercept,case,sex,sexNA,age"], ["age, sex, batch", "intercept,case,b2,sex,age"], ["sex, batch", "intercept,case,b2,sex"], ["Unadjusted", "Unadjusted"], ["age, sex, batch", "intercept,case,b2,b3,b4,b5,b6,b7,b8,b9,b10,b11,b12,b13,sex,age"], ["age, sex, batch", "intercept,case,b2,b3,b4,b5,b6,b7,b8,b9,sex,age"], ["age, sex, batch", "intercept,case,b2,b3,b4,b5,b6,b7,b8,b9,b10,b11,b12,sex,age"], ["age, sex, batch", "intercept,case,b2,b3,b4,b5,b6,b7,b8,b9,b10,b11,sex,age"], ["age, sex, batch", "intercept,case,b2,b3,b4,b5,b6,b7,sex,age"], ["age, sex, batch", "intercept,case,b2,b3,b4,b5,sex,age"], ["sex", "intercept,case,sex"], ["age, sex, batch", "intercept,case,b2,b3,b4,b5,b6,b7,b8,sex,age"], ["Donor fixed effects", "Donor fixed effects"], ["Paired donor", "Paired donor"], ["sex, batch", "intercept,case,b2,b3,b4,sex"], ["sex, batch", "intercept,case,b2,b3,sex"], ["batch", "intercept,case,b2,b3,b4,b5,b6,b7,b8,b9"], ["batch", "intercept,case,b2,b3,b4,b5,b6,b7,b8"], ["batch", "intercept,case,b2,b3,b4,b5,b6"], ["Unadjusted", "intercept,case"], ["age, sex, batch, age missingness", "intercept,case,b2,b3,b4,sex,age,ageNA"], ["age, sex, batch", "intercept,case,b2,b3,b4,sex,age"], ["age, sex, batch", "intercept,case,b2,b3,sex,age"]], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 1, 2, 2, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 0, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 4, 3, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 6, 6, 6, 6, 6, 6, 7, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 8, 8, 9, 9, 10, 11, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 12, 12, 12, 12, 12, 12, 12, 12, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 13, 13, 7, 7, 7, 7, 10, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 5, 5, 14, 14, 14, 14, 15, 15, 14, 15, 14, 14, 14, 14, 15, 14, 14, 14, 14, 14, 15, 14, 15, 14, 14, 14, 15, 14, 15, 14, 14, 14, 14, 15, 14, 15, 14, 15, 14, 14, 14, 14, 15, 14, 15, 14, 15, 14, 14, 14, 14, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 16, 16, 16, 17, 4, 16, 16, 16, 16, 17, 4, 4, 4, 4, 4, 4, 10, 10, 10, 10, 18, 19, 20, 20, 21, 22, 22, 23, 24, 22, 22, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 14, 14, 14, 14, 14, 14, 15, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 15, 14, 14, 14, 14, 14, 14, 14, 15, 14, 14, 14, 14, 14, 14, 14, 14, 14, 15, 14, 15, 14, 14, 14, 14, 14, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 14, 14, 14, 14, 14, 14, 14, 15, 15, 15, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 14, 14, 14, 14, 14, 14, 15, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 15, 14, 14, 15, 14, 14, 14, 14, 14, 14, 15, 15, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 15, 14, 14, 15, 14, 14, 14, 14, 14, 14, 15, 15, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14, 15, 15, 14, 14, 15, 14, 14, 14, 14, 14, 14, 14, 14, 15, 15, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 14, 14, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 21, 21, 21, 21, 21, 21, 21, 21, 21, 21, 21, 21, 21, 21, 21, 21]];
  const designs266 = new Map(rows.map((r, i) => [r.key, terms266[indices266[i]]]));
  const adjusted266 = r => designs266.get(r.key)[0] !== 'Unadjusted';
  const groups263 = new Map(),
    matches263 = new Map();
  for (const r of rows) {
    if (r.category !== 'control' || !r.dx || !r.site || r.paired || r.basis !== 'arm') continue;
    const code = JSON.stringify([r.dx, r.site, r.mode, r.level, r.cluster]);
    if (!groups263.has(code)) groups263.set(code, []);
    groups263.get(code).push(r);
  }
  for (const group of groups263.values()) {
    if (new Set(group.map(r => r.source)).size < 2) continue;
    for (const r of group) matches263.set(r.key, group);
  }
  function launch263(key) {
    return gene && matches263.has(key) ? '<button type="button" data-forest263="' + e(key) + '" aria-haspopup="dialog">Across studies</button>' : '';
  }
  let first263 = true;
  function follow263() {
    if (!first263) return;
    first263 = false;
    if (!gene || par.getAll('across').length !== 1) return;
    const key = par.get('across');
    if (!matches263.has(key) || !selected.some(r => r.key === key)) return;
    open263(key, par.get('exclude') === '1', par.get('healthy') === '1', par.get('covariates'));
  }
  function open263(key, exclude = false, healthy = false, adjust = '') {
    const row = catalog.get(key),
      group = matches263.get(key);
    if (!row || !group || !gene || document.getElementById('forest263')) return;
    const genes = panel261 || new Map([[gene, hits]]);
    const reversed = flip;
    const dialog = document.createElement('dialog');
    dialog.id = 'forest263';
    dialog.setAttribute('aria-labelledby', 'title263');
    dialog.innerHTML = '<div class="top263"><strong id="title263">Across studies · ' + e(row.disease) + ' · ' + e(row.site.replaceAll('_', ' ')) + ' · ' + e(row.label) + (row.level === 'subtype' ? ' (' + e(row.cluster) + ')' : '') + '</strong><button autofocus type="button">Close</button></div>' + '<div class="inside263"><div class="tools263"><label>Gene <select>' + options([...genes.keys()].map(k => [k, k])) + '</select></label>' + '<label><input type="checkbox" id="omit263"> Exclude ' + e(shortid(row.project)) + ' source</label>' + '<label><input type="checkbox" id="health263"> Healthy controls only</label>' + '<button type="button" id="file263">Download TSV ↓</button></div>' + '<div class="info263" role="status"></div><div id="studies263"></div>' + '<details><summary>How studies are matched</summary><p>All study-control models with the same disease, organ, assay and population code are included across projects. The filters on the previous screen apply only to the starting model. Tissue sites and control groups may differ. Healthy controls require an explicit label. Adjustment refers to model covariates such as age, sex or batch. It is separate from BH correction. The filter selects existing estimates without refitting.</p>' + '<p>Each source contributes one direction from its tested models. Mixed includes opposite signs or zero. The intervals are model-specific 95% confidence intervals. BH q uses all genes tested in that model. No estimates are pooled. Donors may recur across groups.</p></details></div>';
    document.body.append(dialog);
    const get = s => dialog.querySelector(s);
    const pick = get('select'),
      omit = get('#omit263'),
      only = get('#health263'),
      file = get('#file263');
    pick.value = gene;
    if (genes.size === 1) pick.disabled = true;
    omit.checked = exclude;
    only.checked = healthy;
    const designs = new Set(group.map(r => adjusted266(r)));
    const filter = document.createElement('label');
    filter.innerHTML = 'Adjustment <select id="adjust266"><option value="">All models</option><option value="yes">With covariates</option><option value="no">Unadjusted</option></select>';
    const adjustment = filter.querySelector('select');
    if (designs.size > 1) {
      file.before(filter);
      if (['yes', 'no'].includes(adjust)) adjustment.value = adjust;
    }
    const healthyArm = r => /^healthy( controls?)?$/i.test(r.b);
    if (!group.some(healthyArm) && !healthy) only.closest('label').hidden = true;
    function draw() {
      const map = genes.get(pick.value);
      const sources = new Map(),
        output = [];
      let bound = 0,
        partial = 0,
        verified = 0,
        passed = 0;
      const status = {
        Higher: 0,
        Lower: 0,
        Mixed: 0,
        'Not tested': 0
      };
      for (const r of group) {
        if (adjustment.value && adjusted266(r) !== (adjustment.value === 'yes')) continue;
        if (omit.checked && r.source === row.source || only.checked && !healthyArm(r)) continue;
        if (!sources.has(r.source)) sources.set(r.source, []);
        const m = base261(r, pick.value, map.get(r.key), reversed);
        if (m.effect != null) {
          bound = Math.max(bound, Math.abs(m.lo), Math.abs(m.hi));
          verified++;
          if (m.q < .05) passed++;
        }
        sources.get(r.source).push(m);
      }
      const tick = 10 ** (Math.floor(Math.log10(bound || 1)) - 1);
      const axis = bound > 0 ? Math.ceil(bound * 1.07 / tick) * tick : 1;
      const pos = v => 50 + 50 * v / axis;
      const number = v => v > 0 ? '+' + num(v) : num(v);
      function plot(m) {
        if (m.effect == null) return '<div>Not tested</div><div></div>';
        const color = m.effect > 0 ? '#bb4827' : m.effect < 0 ? '#155e97' : '#172c44';
        const value = number(m.effect) + ' [' + num(m.lo) + ', ' + num(m.hi) + ']';
        const adj = num(m.q) === '0.05' && m.q < .05 ? '&lt;0.05' : num(m.q);
        return '<div aria-hidden="true"><svg><line x1="0" x2="100%" y1="32" y2="32" stroke="#9aafc3"/>' + '<line x1="50%" x2="50%" y1="1" y2="34" stroke="#425e79" stroke-dasharray="3 2"/>' + '<line x1="' + pos(m.lo) + '%" x2="' + pos(m.hi) + '%" y1="16" y2="16" stroke="' + color + '" stroke-width="2"/>' + '<circle cx="' + pos(m.effect) + '%" cy="16" r="4.5" fill="' + color + '"/>' + '<g font-size="13" fill="#101c2b"><text x="0" y="47">−' + num(axis) + '</text><text x="50%" y="47" text-anchor="middle">0</text><text x="100%" y="47" text-anchor="end">+' + num(axis) + '</text></g></svg></div>' + '<div class="numbers263"><span class="range263">' + value + '</span><span>P ' + num(m.p) + ' · BH q ' + adj + '</span></div>';
      }
      const all = [...sources].sort(([a], [b]) => +(b === row.source) - +(a === row.source));
      const follow = '/analysis?' + new URLSearchParams({
        tool: 'models',
        project: row.id,
        gene: pick.value,
        across: key,
        ...(reversed ? {
          reverse71: 1
        } : {}),
        ...(adjustment.value ? {
          covariates: adjustment.value
        } : {}),
        ...(only.checked ? {
          healthy: 1
        } : {}),
        ...(omit.checked ? {
          exclude: 1
        } : {})
      });
      const items = all.map(([source, records]) => {
        const tested = records.filter(m => m.effect != null);
        const direction = !tested.length ? 'Not tested' : tested.every(m => m.effect > 0) ? 'Higher' : tested.every(m => m.effect < 0) ? 'Lower' : 'Mixed';
        status[direction]++;
        if (tested.length && tested.length < records.length) partial++;
        const label = [...new Set(records.map(m => shortid(m.project)))].join(', ');
        const lines = records.map(m => {
          const [terms, original] = designs266.get(m.model_key);
          const description = terms === 'Unadjusted' ? terms : 'Adjusted for ' + terms;
          output.push({
            ...m,
            adjustment: terms,
            model_terms: original,
            adjustment_filter: adjustment.value || 'all',
            anchor_model: key,
            include_anchor_source: !omit.checked,
            healthy_controls_only: only.checked,
            source_direction: direction,
            source_models_tested: tested.length,
            source_models: records.length,
            reopen: follow
          });
          const active = m.model_key === key;
          return '<div class="study263" data-anchor="' + +active + '" data-model="' + e(m.model_key) + '"><div><strong>' + e(m.group_1) + ' − ' + e(m.group_2) + '</strong>' + '<span>' + e(m.tissue) + ' · ' + m.model_n_1 + ' vs ' + m.model_n_2 + ' donors</span><span>' + e(description) + '</span>' + '<a href="' + e(m.path) + '" target="_blank" rel="noopener">' + (active ? 'Selected model' : m.status === 'tested' ? 'Gene result' : 'Full table') + ' ↗</a></div>' + plot(m) + '</div>';
        }).join('');
        return '<section class="group263"><h3>' + e(label) + '<span>' + direction + ' · ' + tested.length + ' of ' + records.length + ' tested</span></h3>' + lines + '</section>';
      }).join('');
      const detail = Object.entries(status).map(([s, n]) => n + ' ' + s.toLowerCase()).join(' · ');
      get('.info263').innerHTML = '<strong>' + e(pick.value) + ' · ' + (row.mode === 'cell' ? 'scRNA' : 'snRNA') + ' · ' + (reversed ? 'control − disease' : 'disease − control') + ' · log₂FC [95% CI]</strong><br>' + (all.length ? '<b>' + all.length + ' study source' + (all.length === 1 ? '' : 's') + '</b> · ' + detail + (partial ? ' (' + partial + ' partially tested)' : '') + '<br>' + verified + ' of ' + output.length + ' models tested · ' + passed + ' at BH q &lt; 0.05' : 'No study sources match these filters.');
      get('#studies263').innerHTML = items;
      file.disabled = !output.length;
      file.onclick = () => saveRows('HiMOHub_across_studies', output);
    }
    get('.top263 button').onclick = () => dialog.close();
    dialog.addEventListener('close', () => dialog.remove(), {
      once: true
    });
    adjustment.onchange = pick.onchange = omit.onchange = only.onchange = draw;
    draw();
    dialog.showModal();
  }
  const fields = {
    class: 'Cell class',
    subtype: 'Subtype',
    all: 'All named profiles'
  };
  const classes = new Map(populations.filter(r => r[1] === 'class').map(([key,, label]) => [key, label]));
  const labels = unq(rows.filter(x => x.level === 'subtype').map(x => x.label));
  const records = (items, first) => opts([...items].sort((a, b) => a[1].localeCompare(b[1], 'en')), first);
  const dxOptions = new Map(contrasts.filter(r => r[8]).map(r => [r[8], r[9]]));
  const sites = unq(rows.map(x => x.site)).map(k => [k, k.replaceAll('_', ' ')]);
  const contrastsList = {
    control: 'Study controls',
    activity: 'Activity or lesion',
    treatment: 'Treatment',
    disease: 'Other diseases',
    followup: 'Follow-up'
  };
  const formFields = sel('dx', 'Original disease', records(dxOptions, 'Any disease') + options([['uncoded', 'No disease code']])) + sel('site', 'Tissue', opts(sites, 'All tissues')) + sel('project', 'Project', records(projects.map(([id, p]) => [String(id), shortid(p)]), 'All projects')) + sel('category', 'Comparison', opts(Object.entries(contrastsList), 'Any contrast')) + sel('assay', 'Assay', opts([['cell', 'Single-cell RNA'], ['nucleus', 'Single-nucleus RNA']], 'Both assays')) + sel('lineage', 'Cell class', records(classes, 'All classes')) + sel('scope', 'Population level', opts(Object.entries(fields), 'All levels')) + sel('subtype', 'Subtype', opts(labels, 'All subtypes')) + sel('design', 'Design', opts([['paired', 'Paired'], ['independent', 'Independent']], 'Both designs')) + '<label>Min. per group<input type="number" name="min" min="1" max="99999" step="1" placeholder="Donors"></label>';
  const order = [['size', 'Most donors per group'], ['tests', 'Most tested genes'], ['project', 'Project name']];
  const geneOrder = [['q', 'Lowest BH q'], ['effect', 'Largest |log₂FC|']];
  start30('RNA reference models', '<div class="bar30">' + a30('/analysis', '← Study analyses') + a30('/evidence?tab=models', 'Donor comparisons') + '</div>', '<section id="models243"><form id="filters243" autocomplete="off">' + formFields + '</form>' + '<div class="bar30"><form id="gene243" autocomplete="off"><label>Genes <input type="search" name="gene" placeholder="1–8 genes, e.g. S100A8, S100A9" maxlength="500" spellcheck="false"></label>' + '<button type="submit">Show effects</button><button type="button" id="clearGene243" hidden>Clear gene</button></form>' + sel('tested', 'Gene coverage', opts([['yes', 'Tested'], ['no', 'Not tested']], 'All models')) + '<span id="message243" role="status"></span></div>' + '<div class="bar30 controls243">' + sel('sort', 'Sort by', options(order)) + '<label id="order261" hidden></label>' + '<button type="button" id="flip243" aria-pressed="false">Reverse groups</button>' + '<button type="button" id="reset243">Reset</button><button type="button" id="download243">Download TSV ↓</button></div>' + '<div class="bar30"><strong id="summary243" role="status"></strong><nav id="pages243" aria-label="Reference model pages"></nav></div>' + '<p id="note261" hidden>log₂FC <i class="up261"></i> higher in group 1 <i class="down261"></i> higher in group 2 · outlined cells meet BH q &lt; 0.05 within a model · — untested</p>' + '<div id="list243"></div><details><summary>Counts and direction</summary>' + '<p>Each row is a fitted donor expression model. The minimum applies to both groups or to complete pairs. Group size is ranked by the smaller fitted arm, then by donors per model. A study source can include several projects. People can recur across models.</p>' + '<p>Disease follows the original first group or a documented cohort. Study controls can have other diagnoses. Reversing group order preserves these filters and changes the sign of log₂ fold change. BH q is adjusted across all genes tested in that model.</p>' + '<p>For multiple genes, direction filters require every gene to be tested. The comparison uses the sign of each estimate, irrespective of BH q. A zero effect has no direction. Color intensity saturates at an absolute log₂FC of 2. Models may share donors. Query genes do not change the original testing family.</p>' + '<p>Use as reference opens the full model in a new matrix analysis. The optional gene search affects the preview and gene link only.</p></details></section>');
  const root = $('#models243'),
    filter = $('#filters243'),
    lookup = $('#gene243'),
    message = $('#message243');
  const getField = k => root.querySelector('[name="' + k + '"]');
  const value = k => getField(k).value;
  const pageSize = 12;
  let page = 1,
    flip = par.get('reverse71') === '1',
    hits = null,
    gene = '',
    pending = 0,
    selected = [],
    loading = false,
    counts;
  const scope = getField('scope'),
    subtype = getField('subtype'),
    lineage = getField('lineage');
  const sort = getField('sort'),
    tested = getField('tested');
  function subtypes() {
    const current = scope.value === 'all' ? '' : subtype.value;
    const items = unq(rows.filter(r => r.level === 'subtype' && (!lineage.value || r.lineage === lineage.value)).map(r => r.label));
    subtype.innerHTML = opts(items, 'All subtypes');
    if (items.includes(current)) subtype.value = current;
    if (scope.value && scope.value !== 'subtype') subtype.value = '';
    if (scope.value === 'all') lineage.value = '';
    subtype.disabled = !!scope.value && scope.value !== 'subtype';
    lineage.disabled = scope.value === 'all';
  }
  // Remember only a public model key and link position on this history entry.
  const list247 = $('#list243');
  list247.addEventListener('click', ev => {
    const btn = ev.target.closest('[data-forest263]');
    if (btn) open263(btn.dataset.forest263);
  });
  list247.addEventListener('click', ev => {
    const link = ev.target.closest('a'),
      row = link?.closest('tr[data-key]');
    if (!row || ev.defaultPrevented || ev.button || ev.ctrlKey || ev.metaKey || ev.altKey || ev.shiftKey || link.target) return;
    const index = [...row.querySelectorAll('a')].indexOf(link);
    history.replaceState({
      ...history.state,
      model247: [row.dataset.key, index]
    }, '');
  });
  function restore247() {
    const state = history.state;
    if (!state?.model247) return;
    const [key, index] = Array.isArray(state.model247) ? state.model247 : [];
    delete state.model247;
    history.replaceState(state, '');
    if (performance.getEntriesByType('navigation')[0]?.type !== 'back_forward') return;
    const row = [...list247.querySelectorAll('tr[data-key]')].find(r => r.dataset.key === key);
    const link = row?.querySelectorAll('a')[index];
    if (!link) return;
    requestAnimationFrame(() => {
      if (!link.isConnected || root.contains(document.activeElement)) return;
      link.focus({
        preventScroll: true
      });
      if (panel261) {
        link.scrollIntoView({
          block: 'center',
          inline: 'center',
          behavior: 'instant'
        });
        if (link.closest('td') && list247.scrollWidth > list247.clientWidth) {
          const edge = row.firstElementChild.getBoundingClientRect().right + 4;
          if (link.getBoundingClientRect().left < edge) list247.scrollLeft -= edge - link.getBoundingClientRect().left;
        }
        return;
      }
      const box = row.getBoundingClientRect();
      if (box.top < 0 || box.bottom > innerHeight) row.scrollIntoView({
        block: 'center',
        behavior: 'instant'
      });
    });
  }
  function refreshQuery() {
    const params = new URLSearchParams({
      tool: 'models'
    });
    for (const el of filter.elements) if (el.value && !el.disabled) params.set(el.name, el.value);
    if (flip) params.set('reverse71', '1');
    if (sort.value !== 'size') params.set('sort', sort.value);
    if (panel261) {
      params.set('panel', [...panel261.keys()].join(','));
      if (tested.value) params.set('tested', tested.value);
      if (['q', 'effect'].includes(sort.value)) params.set('priority', gene);
    } else if (gene) {
      params.set('gene', gene);
      if (tested.value) params.set('tested', tested.value);
    }
    if (page > 1) params.set('page', String(page));
    history.replaceState(history.state, '', '/analysis?' + params);
    restore247();
  }
  function orient(r) {
    return base261(r, gene, hits?.get(r.key), flip);
  }
  function base261(r, gene, point, flip) {
    const direction = +flip;
    const base = {
      study_id: r.id,
      project: r.project,
      source_group: r.source,
      contrast_key: r.cid,
      model_key: r.key,
      original_disease: r.disease,
      original_disease_code: r.dx,
      diagnosis_basis: r.basis,
      comparison: r.category,
      tissue: r.tissue,
      site: r.site,
      modality: r.mode,
      level: r.level,
      population: r.label,
      population_code: r.cluster,
      design: r.paired ? 'paired' : 'independent',
      group_1: flip ? r.b : r.a,
      group_2: flip ? r.a : r.b,
      model_n_1: flip ? r.n2 : r.n1,
      model_n_2: flip ? r.n1 : r.n2,
      model_donors: r.donors,
      model_profiles: r.profiles,
      tested_genes: r.tested,
      effect_unit: 'log2_fold_change',
      effect_direction: 'group_1_minus_group_2',
      orientation: flip ? 'reverse' : 'forward'
    };
    if (gene) Object.assign(base, {
      gene,
      status: point ? 'tested' : 'not tested',
      effect: point ? flip ? -point.effect : point.effect : null,
      lo: point ? flip ? -point.hi : point.lo : null,
      hi: point ? flip ? -point.lo : point.hi : null,
      p: point?.p ?? null,
      q: point?.q ?? null
    });
    base.path = '/study?' + new URLSearchParams({
      id: r.id,
      tab: 'genes',
      model: r.key,
      reverse71: direction,
      ...(point ? {
        gene
      } : {})
    });
    base.reference = '/workspace?' + new URLSearchParams({
      rna239: r.key,
      reverse71: direction
    });
    return base;
  }
  function choose() {
    const f = Object.fromEntries(new FormData(filter));
    const min = Number(f.min) || 0;
    const list = rows.filter(r => (!f.dx || f.dx === (r.dx || 'uncoded')) && (!f.site || f.site === r.site) && (!f.project || f.project === String(r.id)) && (!f.category || f.category === r.category) && (!f.assay || f.assay === r.mode) && (!f.design || f.design === (r.paired ? 'paired' : 'independent')) && (!f.scope || f.scope === r.level) && (!f.lineage || f.lineage === r.lineage) && (!f.subtype || r.level === 'subtype' && f.subtype === r.label) && r.min >= min && show261(r));
    if (panel261) sortable261(list);
    const dir = sort.value;
    const score = r => dir === 'q' ? hits?.get(r.key)?.q ?? 2 : -(hits?.has(r.key) ? Math.abs(hits.get(r.key).effect) : -1);
    const cmp = dir === 'tests' ? (a, b) => b.tested - a.tested : dir === 'project' ? (a, b) => a.project.localeCompare(b.project, 'en') : ['q', 'effect'].includes(dir) ? (a, b) => score(a) - score(b) : () => 0;
    return list.sort((a, b) => cmp(a, b) || b.min - a.min || b.donors - a.donors || (a.key < b.key ? -1 : a.key > b.key ? 1 : 0));
  }
  const num = x => x === 0 ? '0' : Math.abs(x) < .001 ? x.toExponential(2) : String(+x.toPrecision(4));
  const cell = (key, text) => '<td data-label="' + key + '"><div>' + text + '</div></td>';
  const note = t => '<span>' + e(t) + '</span>';
  const size249 = new Map();
  for (const r of rows) size249.set(r.cid, (size249.get(r.cid) || 0) + 1);
  let loading249 = null;
  function fetch249() {
    if (!loading249) loading249 = new Promise((ok, bad) => {
      const s = document.createElement('script');
      s.src = '/v30/shared249.js';
      s.onload = () => window.shared249 ? ok(window.shared249) : bad(Error());
      s.onerror = () => bad(Error());
      document.head.append(s);
    }).catch(err => {
      loading249 = null;
      throw err;
    });
    return loading249;
  }
  function common249(m, meta) {
    const [paired, keys, numbers] = meta[m.contrast_key];
    const step = paired ? 1 : 2;
    const i = keys.indexOf(m.model_key),
      length = keys.length;
    if (i < 0 || length !== size249.get(m.contrast_key) || !Array.isArray(numbers) || new Set(keys).size !== length || numbers.length !== length * (length - 1) * step / 2 || !!paired !== (m.design === 'paired')) throw Error();
    return keys.map((key, j) => {
      if (j === i) return null;
      const row = orient(catalog.get(key));
      if (row.contrast_key !== m.contrast_key || row.design !== m.design || row.group_1 !== m.group_1 || row.group_2 !== m.group_2) throw Error();
      const b = Math.max(i, j);
      const offset = (b * (b - 1) / 2 + Math.min(i, j)) * step;
      const c1 = numbers[offset + (!paired && flip ? 1 : 0)],
        c2 = numbers[offset + (!paired && !flip ? 1 : 0)];
      const both = c1 + (paired ? 0 : c2);
      if (![c1, c2].every(n => Number.isSafeInteger(n) && n >= 0) || c1 > Math.min(m.model_n_1, row.model_n_1) || c2 > Math.min(m.model_n_2, row.model_n_2) || both > Math.min(m.model_donors, row.model_donors)) throw Error();
      const onlyA = m.model_donors - both,
        onlyB = row.model_donors - both;
      return {
        project: m.project,
        tissue: m.tissue,
        contrast_key: m.contrast_key,
        design: m.design,
        group_1: m.group_1,
        group_2: m.group_2,
        selected_model: m.model_key,
        selected_population: m.population,
        selected_level: m.level,
        selected_n1: m.model_n_1,
        selected_n2: m.model_n_2,
        other_model: key,
        other_population: row.population,
        other_level: row.level,
        other_n1: row.model_n_1,
        other_n2: row.model_n_2,
        shared_n1: c1,
        shared_n2: c2,
        shared_donors: both,
        selected_only: onlyA,
        other_only: onlyB,
        distinct_donors: both + onlyA + onlyB,
        selected_path: m.path,
        other_path: row.path
      };
    }).filter(Boolean).sort((a, b) => b.shared_donors - a.shared_donors || a.other_only - b.other_only || a.other_population.localeCompare(b.other_population));
  }
  function dialog249(el, other254) {
    const key = el.closest('[data-key]').dataset.key;
    const model = orient(catalog.get(key)),
      paired = model.design === 'paired';
    const d = document.createElement('dialog');
    d.id = 'share249';
    d.setAttribute('aria-labelledby', 'head249');
    d.innerHTML = '<div class="top249"><h2 id="head249">Shared donors</h2><button type="button" autofocus>Close</button></div>' + '<div id="content249" role="status">Loading counts…</div>';
    d.querySelector('button').onclick = () => d.close();
    d.onclose = () => {
      d.remove();
      if (el.isConnected) el.focus({
        preventScroll: true
      });
    };
    document.body.append(d);
    d.showModal();
    const current = d.querySelector('#content249');
    fetch249().then(data => {
      if (!d.open || !el.isConnected) return;
      const table = common249(model, data);
      const line = r => '<tr><td>' + a30(r.other_path, r.other_population) + '<span>' + (r.other_level === 'all' ? '' : e(fields[r.other_level]) + ' · ') + (paired ? fmt(r.other_n1) + ' pairs' : fmt(r.other_n1) + ' vs ' + fmt(r.other_n2)) + '</span></td>' + '<td><b>' + fmt(r.shared_donors) + '</b>' + (paired ? '' : '<span>' + fmt(r.shared_n1) + ' + ' + fmt(r.shared_n2) + '</span>') + '</td>' + '<td>' + fmt(r.selected_only) + '</td><td>' + fmt(r.other_only) + '</td></tr>';
      current.innerHTML = '<p><strong>' + e(shortid(model.project)) + ' · ' + e(model.tissue) + '</strong></p>' + '<div class="ref249"><b>Selected</b> ' + e(model.population) + (model.level === 'all' ? '' : ' · ' + e(fields[model.level])) + '<br>' + e(model.group_1) + ' (' + fmt(model.model_n_1) + ') vs ' + e(model.group_2) + ' (' + fmt(model.model_n_2) + ')</div>' + '<div class="top249"><b>All other models in this comparison</b><button type="button">Download TSV</button></div>' + '<p>' + (paired ? 'Each complete pair counts as one donor.' : 'Shared counts show group 1 + group 2.') + '</p>' + '<div class="scroll249" tabindex="0"><table><thead><tr><th>Other population</th><th>Shared</th><th>Selected only</th><th>Other only</th></tr></thead><tbody>' + table.map(line).join('') + '</tbody></table></div>';
      const search = document.createElement('input');
      search.type = 'search';
      search.placeholder = 'Find a population';
      search.setAttribute('aria-label', search.placeholder);
      const download = current.querySelector('button');
      download.before(search);
      const lines = [...current.querySelectorAll('tbody tr')];
      const count = current.querySelector('.top249 b');
      let shown = table;
      search.oninput = () => {
        const q = search.value.trim().toLowerCase();
        shown = table.filter((r, i) => {
          const keep = r.other_population.toLowerCase().includes(q);
          lines[i].hidden = !keep;
          return keep;
        });
        count.textContent = shown.length + ' of ' + table.length + ' other models in this comparison';
        download.disabled = !shown.length;
      };
      if (other254) {
        const pos = table.findIndex(r => r.other_model === other254);
        if (pos < 0) throw Error();
        const exact = table[pos];
        // Start with the exact model key even if a shorter population label
        // matches several rows. Any edit restores the normal text search.
        search.value = exact.other_population;
        shown = [exact];
        lines.forEach((el, i) => {
          el.hidden = i !== pos;
        });
        count.textContent = '1 of ' + table.length + ' other models · ' + fmt(exact.distinct_donors) + ' distinct donors';
      }
      for (const link of current.querySelectorAll('a')) {
        link.target = '_blank';
        link.rel = 'noopener';
        link.title = 'Open model in a new tab';
      }
      download.onclick = () => saveRows('HiMOHub_shared_donors', shown);
    }).catch(() => {
      if (d.open) current.textContent = 'Shared counts could not be verified. Close and retry.';
    });
  }
  $('#list243').addEventListener('click', ev => {
    const btn = ev.target.closest('[data-common249]');
    if (btn && !document.querySelector('#share249')) dialog249(btn);
  });
  function record(m) {
    const summary = m.design === 'paired' ? fmt(m.model_donors) + ' pairs' : fmt(m.model_n_1) + ' vs ' + fmt(m.model_n_2);
    const dx = m.original_disease || 'No disease code';
    const detail = m.level === 'subtype' ? classes.get(m.population_code.split('.')[0]) : fields[m.level];
    const links = a30(m.path, m.status === 'tested' ? 'Gene result' : 'Full table') + a30(m.reference, 'Use as reference', 'use243');
    const estimate = m.status === 'tested' ? '<b>' + e(num(m.effect)) + '</b>' + note('BH q ' + num(m.q)) : 'Not tested';
    return '<tr data-key="' + e(m.model_key) + '">' + cell('Study', a30(studyURL(m.study_id, {
      tab: 'overview'
    }), shortid(m.project)) + note(dx + (m.diagnosis_basis === 'cohort' ? ' · cohort' : '')) + note(m.tissue + ' · ' + (m.modality === 'cell' ? 'scRNA' : 'snRNA'))) + cell('Population', e(m.population) + (m.level === 'all' ? '' : note(detail))) + cell('Group 1 − group 2', e(m.group_1) + note('− ' + m.group_2)) + cell('Donors', '<b>' + summary + '</b>' + note(fmt(m.tested_genes) + ' genes') + (size249.get(m.contrast_key) > 1 ? '<button type="button" data-common249 aria-haspopup="dialog">Shared donors</button>' : '')) + (gene ? cell(e(gene) + ' log₂FC', estimate) : '') + cell('Open', links + launch263(m.model_key)) + '</tr>';
  }
  function render() {
    list247.scrollTop = 0;
    list247.setAttribute('aria-busy', String(loading));
    sort.disabled = loading;
    if (loading) {
      list247.replaceChildren();
      $('#pages243').replaceChildren();
      $('#summary243').textContent = '';
      $('#download243').disabled = true;
      return;
    }
    const valid = filter.checkValidity();
    if (!valid) {
      filter.reportValidity();
      selected = [];
    } else selected = choose();
    if (first263 && gene && par.getAll('across').length === 1 && matches263.has(par.get('across'))) {
      const row = selected.findIndex(r => r.key === par.get('across'));
      if (row >= 0) page = Math.floor(row / pageSize) + 1;
    }
    const last = Math.max(1, Math.ceil(selected.length / pageSize));
    page = Math.min(last, Math.max(page, 1));
    const count = (n, label) => fmt(n) + ' ' + label + (n === 1 ? '' : 's');
    const distinct = k => new Set(selected.map(r => r[k])).size;
    const total = [count(selected.length, 'model'), count(distinct('cid'), 'comparison'), count(distinct('project'), 'project'), count(distinct('source'), 'study source')].join(' · ');
    $('#summary243').textContent = valid ? total + (panel261 ? panelSummary261() : hits ? ' · ' + fmt(selected.filter(r => hits.has(r.key)).length) + ' tested ' + gene : '') : 'Enter a valid minimum.';
    $('#flip243').textContent = flip ? 'Restore group order' : 'Reverse groups';
    $('#flip243').setAttribute('aria-pressed', String(flip));
    $('#download243').disabled = !selected.length || loading || exporting261;
    const nav = $('#pages243');
    nav.innerHTML = '<button type="button" aria-label="Previous page" ' + (page <= 1 ? 'disabled' : '') + '>‹</button><span>' + page + ' / ' + last + '</span><button type="button" aria-label="Next page" ' + (page >= last ? 'disabled' : '') + '>›</button>';
    nav.firstElementChild.onclick = () => {
      page--;
      render();
    };
    nav.lastElementChild.onclick = () => {
      page++;
      render();
    };
    const body = panel261 ? '' : selected.slice((page - 1) * pageSize, page * pageSize).map(orient).map(record).join('');
    $('#list243').innerHTML = panel261 && selected.length ? table261() : body ? '<table aria-label="Donor expression models"><thead><tr><th>Study and tissue</th><th>Population</th><th>Group 1 − group 2</th><th>Donors</th>' + (gene ? '<th>' + e(gene) + ' log₂FC</th>' : '') + '<th>Open</th></tr></thead><tbody>' + body + '</tbody></table>' : '<p>No models match the selected filters.</p>';
    if (!loading) {
      refreshQuery();
      follow263();
    }
  }
  const submit = lookup.querySelector('[type=submit]'),
    geneInput = lookup.elements.gene;
  let request247;
  const coverage261 = [['', 'All models'], ['any', 'Any gene tested'], ['all', 'Every gene tested'], ['some', 'Partly tested'], ['none', 'None tested'], ['higher', 'All higher'], ['lower', 'All lower'], ['mixed', 'Both directions']];
  let panel261 = null;
  function codes261(text) {
    return text.toUpperCase().trim().split(/[,，;；\s]+/).filter(Boolean);
  }
  function counts261(r) {
    let up = 0,
      down = 0,
      n = 0;
    for (const map of panel261.values()) {
      const x = map.get(r.key);
      if (!x) continue;
      ++n;
      const d = flip ? -x.effect : x.effect;
      if (d > 0) up++;
      if (d < 0) down++;
    }
    return {
      n,
      up,
      down
    };
  }
  function show261(r) {
    if (!panel261) return !hits || !tested.value || hits.has(r.key) === (tested.value === 'yes');
    const cap = panel261.size;
    const {
      n,
      up,
      down
    } = counts261(r);
    return {
      '': true,
      all: n === cap,
      any: n > 0,
      some: n > 0 && n < cap,
      none: n === 0,
      higher: up === cap,
      lower: down === cap,
      mixed: n === cap && up > 0 && down > 0
    }[tested.value] || false;
  }
  function cleanup261() {
    if (!panel261) return;
    panel261 = null;
    tested.innerHTML = options([['', 'All models'], ['yes', 'Tested'], ['no', 'Not tested']]);
    $('#clearGene243').textContent = 'Clear gene';
    $('#order261').hidden = true;
    $('#order261').replaceChildren();
    $('#note261').hidden = true;
    $('#list243').classList.remove('panel261');
  }
  function panelFields261() {
    const holder = $('#order261');
    holder.innerHTML = 'Sort gene <select name="priority261">' + options([...panel261.keys()].map(g => [g, g])) + '</select>';
    const pick = holder.querySelector('select');
    pick.value = gene;
    holder.hidden = !['q', 'effect'].includes(sort.value);
    pick.onchange = () => {
      gene = pick.value;
      hits = panel261.get(gene);
      page = 1;
      render();
    };
    tested.innerHTML = options(coverage261);
    tested.parentElement.hidden = false;
    $('#clearGene243').textContent = 'Clear genes';
    $('#note261').hidden = false;
    $('#list243').classList.add('panel261');
  }
  function sortable261(list) {
    const pick = getField('priority261');
    const ranked = ['q', 'effect'].includes(sort.value);
    const available = Array.from(pick.options).filter(opt => {
      const map = panel261.get(opt.value);
      opt.disabled = !list.some(r => map.has(r.key));
      return !opt.disabled;
    });
    if (available.length && pick.selectedOptions[0]?.disabled) {
      gene = pick.value = available[0].value;
      hits = panel261.get(gene);
    }
    pick.disabled = !available.length;
    for (const opt of sort.options) if (['q', 'effect'].includes(opt.value)) opt.disabled = !available.length;
    if (ranked && !available.length) sort.value = 'size';
    $('#order261').hidden = !['q', 'effect'].includes(sort.value);
  }
  function panelSummary261() {
    let n = 0,
      h = 0,
      l = 0;
    const cap = panel261.size;
    for (const r of selected) {
      const o = counts261(r);
      if (o.n === cap) n++;
      if (o.up === cap) h++;
      if (o.down === cap) l++;
    }
    return ' · ' + fmt(n) + ' tested all ' + cap + ' genes · ' + fmt(h) + ' all higher · ' + fmt(l) + ' all lower';
  }
  function table261() {
    const symbols = [...panel261.keys()];
    const head = symbols.map(k => '<th scope="col">' + e(k) + '</th>').join('');
    function point261(r, symbol) {
      const x = panel261.get(symbol).get(r.key);
      if (!x) return '<td data-label="' + e(symbol) + '"><div class="missing261" title="Not tested" aria-label="Not tested">—</div></td>';
      const scale = Math.min(1, Math.abs(x.effect) / 2);
      const effect = flip ? -x.effect : x.effect,
        hit = x.q < .05;
      const bg = effect > 0 ? '202,70,37' : '21,106,160';
      const qs = num(x.q) === '0.05' && x.q < .05 ? '<0.05' : num(x.q);
      const title = symbol + ' · log₂FC ' + num(effect) + ' · P ' + num(x.p) + ' · BH q ' + qs;
      const target = '/study?' + new URLSearchParams({
        id: r.id,
        tab: 'genes',
        model: r.key,
        reverse71: +flip,
        gene: symbol
      });
      return '<td data-label="' + e(symbol) + '" data-hit261="' + hit + '"><a href="' + e(target) + '" aria-label="' + e(title) + '" title="' + e(title) + '" style="background:rgba(' + bg + ',' + (.04 + scale * .36) + ')"><b>' + (effect > 0 ? '+' : '') + num(effect) + '</b><span>q ' + e(qs) + '</span></a></td>';
    }
    const body = selected.slice((page - 1) * pageSize, page * pageSize).map(r => {
      const m = orient(r);
      const n = m.design === 'paired' ? fmt(m.model_donors) + ' pairs' : fmt(m.model_n_1) + ' vs ' + fmt(m.model_n_2);
      return '<tr data-key="' + e(m.model_key) + '"><th scope="row">' + '<a href="' + e(studyURL(m.study_id, {
        tab: 'overview'
      })) + '">' + e(shortid(m.project)) + '</a> · ' + e(m.tissue) + '<strong>' + e(m.population) + (m.level === 'subtype' ? ' · ' + e(m.population_code) : '') + '</strong>' + '<span>' + e(m.group_1) + ' − ' + e(m.group_2) + ' · ' + n + '</span></th>' + symbols.map(k => point261(r, k)).join('') + '<td class="links261">' + a30('/study?' + new URLSearchParams({
        id: r.id,
        tab: 'genes',
        model: r.key,
        reverse71: +flip
      }), 'Full table') + (size249.get(m.contrast_key) > 1 ? '<button type="button" data-common249 aria-haspopup="dialog">Shared donors</button>' : '') + a30(m.reference, 'Use as reference') + launch263(m.model_key) + '</td></tr>';
    }).join('');
    return '<table data-n261="' + symbols.length + '" aria-label="Gene effects across donor models"><thead><tr><th scope="col">Study · group 1 − group 2</th>' + head + '<th scope="col">Open</th></tr></thead><tbody>' + body + '</tbody></table>';
  }
  let exporting261 = false;
  async function files261() {
    if (exporting261 || !selected.length) return;
    const btn = $('#download243');
    const models = selected.slice(),
      maps = panel261,
      reverse = flip;
    const clean = x => typeof x === 'string' ? x.replace(/[\r\n\t]/g, ' ').replace(/^[=+@-]/, "'$&") : x ?? '';
    exporting261 = true;
    const caption = btn.textContent;
    btn.disabled = true;
    btn.textContent = 'Preparing TSV…';
    try {
      const parts = [];
      let keys,
        lines = [],
        start = performance.now();
      for (const r of models) {
        for (const [symbol, map] of maps) {
          const row = base261(r, symbol, map.get(r.key), reverse);
          if (!keys) {
            keys = Object.keys(row);
            parts.push(keys.join('\t'));
          }
          lines.push(keys.map(k => clean(row[k])).join('\t'));
        }
        if (performance.now() - start >= 7 || lines.length >= 768) {
          parts.push('\n' + lines.join('\n'));
          lines = [];
          if (window.scheduler?.yield) await window.scheduler.yield();else await new Promise(resolve => setTimeout(resolve, 0));
          start = performance.now();
        }
      }
      if (lines.length) parts.push('\n' + lines.join('\n'));
      if (btn.isConnected) dl('HiMOHub_gene_panel.tsv', new Blob(parts, {
        type: 'text/tab-separated-values'
      }));
    } finally {
      exporting261 = false;
      btn.textContent = caption;
      btn.disabled = !selected.length || loading;
    }
  }
  async function search261(symbols, initial) {
    if (symbols.length > 8 || symbols.some(t => !/^[A-Z0-9_.-]{1,60}$/.test(t)) || new Set(symbols).size !== symbols.length) {
      message.textContent = 'Enter up to eight different gene symbols.';
      render();
      return;
    }
    const serial = pending;
    loading = true;
    submit.disabled = true;
    $('#clearGene243').hidden = false;
    message.textContent = 'Checking ' + symbols.length + ' genes…';
    render();
    try {
      const ctrl = request247 = new AbortController();
      const result = await lookup259(symbols, ctrl.signal);
      if (serial !== pending) return;
      panel261 = result;
      gene = initial && result.get(par.get('priority'))?.size ? par.get('priority') : symbols.find(s => result.get(s).size) || symbols[0];
      geneInput.value = symbols.join(', ');
      hits = result.get(gene);
      const missing = symbols.filter(s => !result.get(s).size);
      message.textContent = missing.length ? 'No tests for ' + missing.join(', ') + '.' : '';
      const prior = sort.value;
      sort.innerHTML = options(order.concat(geneOrder));
      sort.value = initial && geneOrder.some(d => d[0] === par.get('sort')) ? par.get('sort') : prior;
      panelFields261();
      if (initial && coverage261.some(d => d[0] === par.get('tested'))) tested.value = par.get('tested');
    } catch {
      if (serial !== pending) return;
      cleanup261();
      gene = '';
      hits = null;
      message.textContent = 'The gene panel could not be verified. Showing models only.';
    }
    request247 = null;
    loading = false;
    submit.disabled = false;
    render();
  }
  function release() {
    cleanup261();
    request247?.abort();
    request247 = null;
    ++pending;
    loading = false;
    gene = '';
    hits = null;
    message.textContent = '';
    tested.value = '';
    tested.parentElement.hidden = true;
    $('#clearGene243').hidden = true;
    submit.disabled = false;
    if (['effect', 'q'].includes(sort.value)) sort.value = 'size';
    const prev = sort.value;
    sort.innerHTML = options(order);
    sort.value = prev;
  }
  function manifest() {
    // Independent number of tests per symbol from the complete S67 model index.
    if (!counts) counts = new Promise((resolve, reject) => {
      const script = document.createElement('script');
      script.src = '/v30/modelcounts243.js';
      script.onload = () => {
        if (window.modelCounts243) resolve(window.modelCounts243);else reject(Error());
      };
      script.onerror = () => reject(Error());
      document.head.append(script);
    }).catch(err => {
      counts = null;
      throw err;
    });
    return counts;
  }
  function checked(symbol, data, size) {
    if (data.gene !== symbol || data.contrasts !== contrasts.length || data.models !== rows.length || data.projects !== projects.length || data.status !== (size ? 'ok' : 'not_tested') || !Array.isArray(data.rows) || data.rows.length !== size) throw Error();
    const out = new Map();
    for (const x of data.rows) {
      const r = catalog.get(x.key);
      if (!r || out.has(x.key) || x.gene !== symbol || r.id !== x.id || r.project !== x.project || r.source !== x.source || r.cid !== x.cid || r.a !== x.case || r.b !== x.ref || r.n1 !== x.n_case || r.n2 !== x.n_ref || r.paired !== x.paired || r.donors !== x.n_donors || r.label !== x.label || r.tissue !== x.tissue || r.tested !== x.genes || r.profiles !== x.profiles || ![x.effect, x.lo, x.hi, x.p, x.q].every(Number.isFinite) || x.lo > x.hi || x.p < 0 || x.p > 1 || x.q < 0 || x.q > 1) throw Error();
      out.set(x.key, x);
    }
    return out;
  }
  // The fingerprint covers all S243 model attributes, in the release index order.
  let directory259;
  function stamp259() {
    if (!directory259) {
      const fields = rows.map(r => [r.key, r.id, r.project, r.source, r.cid, r.a, r.b, r.n1, r.n2, r.paired, r.donors, r.label, r.tissue, r.tested, r.profiles, r.site, r.mode, r.dx, r.disease, r.basis, r.category, r.cluster, r.level]);
      directory259 = crypto.subtle.digest('SHA-256', new TextEncoder().encode(JSON.stringify(fields))).then(buf => Array.from(new Uint8Array(buf), n => n.toString(16).padStart(2, '0')).join('')).catch(err => {
        directory259 = null;
        throw err;
      });
    }
    return directory259;
  }
  async function lookup259(symbols, signal) {
    const ensureActive = () => {
      if (signal?.aborted) throw new DOMException('Gene lookup cancelled.', 'AbortError');
    };
    ensureActive();
    if (!Array.isArray(symbols) || symbols.length < 1 || symbols.length > 8) throw Error('Choose one to eight public genes.');
    const wanted = Array.from(symbols, s => {
      if (typeof s !== 'string' || !/^[A-Za-z0-9_.-]{1,60}$/.test(s.trim())) throw Error('Check each gene symbol.');
      return s.trim().toUpperCase();
    });
    if (new Set(wanted).size !== wanted.length) throw Error('Choose distinct gene symbols.');
    const compact = !!window.crypto?.subtle?.digest;
    if (wanted.length > 1 && !compact) throw Error('Open a secure site to check more than one gene.');
    const headers = compact ? {
      'X-HiMOHub-Models': '259'
    } : {};
    const query = fetch('/api/donors70?' + new URLSearchParams({
      gene: wanted.join(',')
    }), {
      signal,
      headers
    }).then(r => {
      if (!r.ok) throw Error('Public gene effects unavailable.');
      return r.json();
    });
    const [index, data, stamp] = await Promise.all([manifest(), query, compact ? stamp259() : null]);
    ensureActive();
    const bad = () => {
      throw Error('Incomplete public results or incompatible model catalogue.');
    };
    const verify = (g, payload, n) => {
      try {
        return checked(g, payload, n);
      } catch {
        bad();
      }
    };
    const size = g => Object.hasOwn(index, g) ? index[g] : 0;
    if (!data || typeof data !== 'object' || !Array.isArray(data.rows)) bad();
    // Legacy single-symbol endpoint, including older servers that ignore the header.
    if (wanted.length === 1 && !Object.hasOwn(data, 'format') && Array.isArray(data.coverage)) {
      const g = wanted[0];
      return new Map([[g, verify(g, data, size(g))]]);
    }
    if (!compact || data.format !== 'genes259' || data.directory !== stamp || data.rows.length > wanted.length * rows.length || ![data.symbols, data.counts, data.status].every(a => Array.isArray(a) && a.length === wanted.length)) bad();
    const out = new Map();
    let pos = 0;
    for (const [i, g] of wanted.entries()) {
      const n = size(g);
      if (data.symbols[i] !== g || data.counts[i] !== n || !Number.isSafeInteger(n) || n < 0 || n > rows.length || pos + n > data.rows.length) bad();
      const full = [];
      for (let end = pos + n; pos < end; pos++) {
        const x = data.rows[pos],
          r = catalog.get(x?.key);
        if (!r || x.gene !== g || Object.keys(x).length !== 8 || !Number.isInteger(x.i) || rows[x.i] !== r) bad();
        full.push({
          gene: x.gene,
          key: x.key,
          effect: x.effect,
          lo: x.lo,
          hi: x.hi,
          p: x.p,
          q: x.q,
          id: r.id,
          project: r.project,
          source: r.source,
          cid: r.cid,
          case: r.a,
          ref: r.b,
          n_case: r.n1,
          n_ref: r.n2,
          paired: r.paired,
          n_donors: r.donors,
          label: r.label,
          tissue: r.tissue,
          genes: r.tested,
          profiles: r.profiles
        });
      }
      out.set(g, verify(g, {
        ...data,
        gene: g,
        status: data.status[i],
        rows: full
      }, n));
    }
    if (pos !== data.rows.length) bad();
    ensureActive();
    return out;
  }
  async function lookupGene(initial) {
    const ask = geneInput.value.trim().toUpperCase();
    release();
    if (!initial) page = 1;
    const symbols = codes261(ask);
    if (symbols.length > 1) return search261(symbols, initial);
    if (!/^[A-Z0-9_.-]{1,60}$/.test(ask)) {
      message.textContent = 'Enter one gene symbol.';
      render();
      return;
    }
    const serial = pending;
    loading = true;
    submit.disabled = true;
    $('#clearGene243').hidden = false;
    message.textContent = 'Checking ' + ask + '…';
    render();
    try {
      const controller = request247 = new AbortController();
      const matches = await lookup259([ask], controller.signal);
      if (serial !== pending) return;
      hits = matches.get(ask);
      gene = ask;
      geneInput.value = ask;
      message.textContent = hits.size ? '' : 'No model tested this symbol.';
      tested.parentElement.hidden = false;
      const prior = sort.value;
      sort.innerHTML = options(order.concat(geneOrder));
      sort.value = initial && geneOrder.some(a => a[0] === par.get('sort')) ? par.get('sort') : prior;
      if (initial && ['yes', 'no'].includes(par.get('tested'))) tested.value = par.get('tested');
    } catch {
      if (serial !== pending) return;
      request247?.abort();
      message.textContent = 'Gene effects unavailable or incomplete. Showing models only.';
    }
    request247 = null;
    loading = false;
    submit.disabled = false;
    render();
  }
  filter.onsubmit = event => event.preventDefault();
  filter.onchange = () => {
    subtypes();
    page = 1;
    render();
  };
  getField('min').oninput = () => {
    page = 1;
    render();
  };
  sort.onchange = tested.onchange = () => {
    page = 1;
    render();
  };
  lookup.onsubmit = event => {
    event.preventDefault();
    lookupGene(false);
  };
  geneInput.oninput = () => {
    if (gene || loading || message.textContent) {
      release();
      page = 1;
      render();
    }
  };
  $('#clearGene243').onclick = () => {
    geneInput.value = '';
    release();
    page = 1;
    render();
  };
  $('#flip243').onclick = () => {
    flip = !flip;
    page = 1;
    render();
  };
  $('#reset243').onclick = () => {
    filter.reset();
    lookup.reset();
    release();
    sort.value = 'size';
    flip = false;
    page = 1;
    subtypes();
    render();
  };
  $('#download243').onclick = () => {
    if (loading || !selected.length) return;
    if (panel261) return files261();
    saveRows('HiMOHub_reference_models', selected.map(orient));
  };
  // Resolve a public two-model comparison once. The normal first render removes
  // the transient parameters and retains the selected project and actual page.
  function request254() {
    if (!par.has('selected249') && !par.has('other249')) return null;
    const keys = ['tool', 'project', 'selected249', 'other249'];
    if ([...par.keys()].length !== keys.length || !keys.every(k => par.getAll(k).length === 1) || par.get('tool') !== 'models') return null;
    const a = catalog.get(par.get('selected249')),
      b = catalog.get(par.get('other249'));
    if (!a || !b || a === b || a.cid !== b.cid || a.id !== b.id || a.project !== b.project || a.paired !== b.paired || a.a !== b.a || a.b !== b.b || a.tissue !== b.tissue || String(a.id) !== par.get('project') || value('project') !== par.get('project') || !['class', 'subtype'].includes(a.level) || !['class', 'subtype'].includes(b.level)) return null;
    const pos = choose().findIndex(x => x.key === a.key);
    return pos < 0 ? null : {
      first: a.key,
      other: b.key,
      page: Math.floor(pos / pageSize) + 1
    };
  }
  function locate254(pair) {
    const row = [...list247.querySelectorAll('tr[data-key]')].find(r => r.dataset.key === pair.first);
    const btn = row?.querySelector('[data-common249]');
    if (!btn || !btn.isConnected || document.querySelector('#share249')) return;
    btn.scrollIntoView({
      block: 'center',
      behavior: 'instant'
    });
    dialog249(btn, pair.other);
    const live = document.querySelector('#share249');
    if (!live) return;
    // Back/forward cache can keep a modal open even after URL normalization.
    const release = () => {
      if (live.open) live.close();
    };
    window.addEventListener('pagehide', release, {
      once: true
    });
    live.addEventListener('close', () => window.removeEventListener('pagehide', release), {
      once: true
    });
  }
  for (const el of [...filter.elements, sort]) {
    const pick = par.get(el.name);
    if (!pick || par.getAll(el.name).length !== 1) continue;
    if (el === getField('min') ? /^[1-9]\d{0,4}$/.test(pick) : [...el.options].some(op => op.value === pick)) el.value = pick;
  }
  page = /^[1-9]\d{0,4}$/.test(par.get('page')) ? +par.get('page') : 1;
  subtypes();
  release();
  if (par.getAll('panel').length === 1 && !par.has('gene') && par.get('panel').length <= 500 && codes261(par.get('panel')).length > 1) {
    geneInput.value = par.get('panel');
    lookupGene(true);
  } else if (par.getAll('gene').length === 1 && /^[A-Za-z0-9_.-]{1,60}$/.test(par.get('gene'))) {
    geneInput.value = par.get('gene');
    lookupGene(true);
  } else {
    const pair = request254();
    if (pair) page = pair.page;
    render();
    if (pair) locate254(pair);
  }
};
