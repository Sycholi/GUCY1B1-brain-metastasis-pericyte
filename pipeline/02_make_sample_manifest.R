args = commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(4L, 5L, 6L))
download = read.delim(args[[1]], colClasses = "character")
single_cell_download = download[download$priority %in% as.character(0:2), ]
data_root = path.expand(args[[2]])
project_data = path.expand(args[[3]])
output_dir = args[[4]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
pilot = "--pilot" %in% args[-seq_len(4)]
composition_path = setdiff(args[-seq_len(4)], "--pilot")
stopifnot(length(composition_path) <= 1L)

# Fixed specimen-to-patient map transcribed from A/B sample tables, matching
# archival cards and the R7 inclusion list. Unspecified donor identities remain NA.
samples = read.delim(text = "dataset	sample_id	patient_id	histology	tissue_site	modality	chemistry	sort_status	role	file_path
GSE186344	GSM5645888_Melan_1	Melan_1	Melanoma	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645888_Melan_1_barcodes.tsv.gz|GSM5645888_Melan_1_features.tsv.gz|GSM5645888_Melan_1_matrix.mtx.gz
GSE186344	GSM5645889_Melan_2	Melan_2	Melanoma	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645889_Melan_2_barcodes.tsv.gz|GSM5645889_Melan_2_features.tsv.gz|GSM5645889_Melan_2_matrix.mtx.gz
GSE186344	GSM5645890_Melan_3	Melan_3	Melanoma	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645890_Melan_3_barcodes.tsv.gz|GSM5645890_Melan_3_features.tsv.gz|GSM5645890_Melan_3_matrix.mtx.gz
GSE186344	GSM5645891_Breast_1	Breast_1	Breast	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645891_Breast_1_barcodes.tsv.gz|GSM5645891_Breast_1_features.tsv.gz|GSM5645891_Breast_1_matrix.mtx.gz
GSE186344	GSM5645892_Breast_2	Breast_2	Breast	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645892_Breast_2_barcodes.tsv.gz|GSM5645892_Breast_2_features.tsv.gz|GSM5645892_Breast_2_matrix.mtx.gz
GSE186344	GSM5645893_Breast_3	Breast_3	Breast	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645893_Breast_3_barcodes.tsv.gz|GSM5645893_Breast_3_features.tsv.gz|GSM5645893_Breast_3_matrix.mtx.gz
GSE186344	GSM5645894_Lung_1	Lung_1	Lung_unspecified	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645894_Lung_1_barcodes.tsv.gz|GSM5645894_Lung_1_features.tsv.gz|GSM5645894_Lung_1_matrix.mtx.gz
GSE186344	GSM5645895_Lung_2	Lung_2	Lung_unspecified	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645895_Lung_2_barcodes.tsv.gz|GSM5645895_Lung_2_features.tsv.gz|GSM5645895_Lung_2_matrix.mtx.gz
GSE186344	GSM5645896_Lung_3	Lung_3	Lung_unspecified	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645896_Lung_3_barcodes.tsv.gz|GSM5645896_Lung_3_features.tsv.gz|GSM5645896_Lung_3_matrix.mtx.gz
GSE186344	GSM5645897_Ovarian_1	Ovarian_1	Ovary	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645897_Ovarian_1_barcodes.tsv.gz|GSM5645897_Ovarian_1_features.tsv.gz|GSM5645897_Ovarian_1_matrix.mtx.gz
GSE186344	GSM5645898_Ovarian_2	Ovarian_2	Ovary	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645898_Ovarian_2_barcodes.tsv.gz|GSM5645898_Ovarian_2_features.tsv.gz|GSM5645898_Ovarian_2_matrix.mtx.gz
GSE186344	GSM5645900_Colorectal	Colorectal	CRC	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645900_Colorectal_barcodes.tsv.gz|GSM5645900_Colorectal_features.tsv.gz|GSM5645900_Colorectal_matrix.mtx.gz
GSE186344	GSM5645902_Renal_Cell_Carcinoma	Renal_Cell_Carcinoma	RCC	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645902_Renal_Cell_Carc_barcodes.tsv.gz|GSM5645902_Renal_Cell_Carc_features.tsv.gz|GSM5645902_Renal_Cell_Carc_matrix.mtx.gz
GSE186344	GSM5645904_Unknown_Carc.	Unknown_Carc.	Unknown	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645904_Unknown_Carc_barcodes.tsv.gz|GSM5645904_Unknown_Carc_features.tsv.gz|GSM5645904_Unknown_Carc_matrix.mtx.gz
GSE186344	GSM5645906_Rhabdomyosarcoma	Rhabdomyosarcoma	Rhabdomyosarcoma	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645906_Rhabdomyosarcoma_barcodes.tsv.gz|GSM5645906_Rhabdomyosarcoma_features.tsv.gz|GSM5645906_Rhabdomyosarcoma_matrix.mtx.gz
GSE186344	GSM5645908_Breast_1_Biological_Replicate	Breast_1	Breast	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSM5645908_Breast_1_biol.rep_barcodes.tsv.gz|GSM5645908_Breast_1_biol.rep_features.tsv.gz|GSM5645908_Breast_1_biol.rep_matrix.mtx.gz
GSE291804	GSM8842592_BRCA_1_GEX	BRCA_1	Breast	BrM	scRNA-seq	10x 5prime v2	unsorted	primary	GSM8842592_BRCA_1_barcodes.tsv.gz|GSM8842592_BRCA_1_features.tsv.gz|GSM8842592_BRCA_1_matrix.mtx.gz
GSE291804	GSM8842594_BRCA_2_GEX	BRCA_2	Breast	BrM	scRNA-seq	10x 5prime v2	unsorted	primary	GSM8842594_BRCA_2_barcodes.tsv.gz|GSM8842594_BRCA_2_features.tsv.gz|GSM8842594_BRCA_2_matrix.mtx.gz
GSE291804	GSM8842596_COAD_1_GEX	COAD_1	CRC	BrM	scRNA-seq	10x 5prime v2	unsorted	primary	GSM8842596_COAD_1_barcodes.tsv.gz|GSM8842596_COAD_1_features.tsv.gz|GSM8842596_COAD_1_matrix.mtx.gz
GSE291804	GSM8842598_LUAD_1_GEX	LUAD_1	LUAD	BrM	scRNA-seq	10x 5prime v2	unsorted	primary	GSM8842598_LUAD_1_barcodes.tsv.gz|GSM8842598_LUAD_1_features.tsv.gz|GSM8842598_LUAD_1_matrix.mtx.gz
GSE291804	GSM8842600_RECT_1_GEX	RECT_1	CRC	BrM	scRNA-seq	10x 5prime v2	unsorted	primary	GSM8842600_RECT_1_barcodes.tsv.gz|GSM8842600_RECT_1_features.tsv.gz|GSM8842600_RECT_1_matrix.mtx.gz
GSE291804	GSM8842602_RNCC_1_GEX	RNCC_1	RCC	BrM	scRNA-seq	10x 5prime v2	unsorted	primary	GSM8842602_RNCC_1_barcodes.tsv.gz|GSM8842602_RNCC_1_features.tsv.gz|GSM8842602_RNCC_1_matrix.mtx.gz
GSE291804	GSM8842604_RNCC_2_GEX	RNCC_1	RCC	BrM	scRNA-seq	10x 5prime v2	unsorted	primary	GSM8842604_RNCC_2_barcodes.tsv.gz|GSM8842604_RNCC_2_features.tsv.gz|GSM8842604_RNCC_2_matrix.mtx.gz
GSE291804	GSM8842606_SCLC_1_GEX	SCLC_1	SCLC	BrM	scRNA-seq	10x 5prime v2	unsorted	primary	GSM8842606_SCLC_1_barcodes.tsv.gz|GSM8842606_SCLC_1_features.tsv.gz|GSM8842606_SCLC_1_matrix.mtx.gz
GSE291804	GSM8842608_SCLC_2_GEX	SCLC_2	SCLC	BrM	scRNA-seq	10x 5prime v2	unsorted	primary	GSM8842608_SCLC_2_barcodes.tsv.gz|GSM8842608_SCLC_2_features.tsv.gz|GSM8842608_SCLC_2_matrix.mtx.gz
GSE131907	LUNG_N01	P0001	LUAD	nLung	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_N06	P0006	LUAD	nLung	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_N08	P0008	LUAD	nLung	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_N09	P0009	LUAD	nLung	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_N18	P0018	LUAD	nLung	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_N19	P0019	LUAD	nLung	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_N20	P0020	LUAD	nLung	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_N28	P0028	LUAD	nLung	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_N30	P0030	LUAD	nLung	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_N31	P0031	LUAD	nLung	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_N34	P0034	LUAD	nLung	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_T06	P0006	LUAD	Primary	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_T08	P0008	LUAD	Primary	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_T09	P0009	LUAD	Primary	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_T18	P0018	LUAD	Primary	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_T19	P0019	LUAD	Primary	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_T20	P0020	LUAD	Primary	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_T25	P0025	LUAD	Primary	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_T28	P0028	LUAD	Primary	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_T30	P0030	LUAD	Primary	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_T31	P0031	LUAD	Primary	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LUNG_T34	P0034	LUAD	Primary	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	EBUS_06	P1006	LUAD	tL/B	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	EBUS_28	P1028	LUAD	tL/B	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	EBUS_49	P1049	LUAD	tL/B	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	BRONCHO_58	P1058	LUAD	tL/B	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	EBUS_10	P1010	LUAD	mLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	BRONCHO_11	P1011	LUAD	mLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	EBUS_12	P1012	LUAD	mLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	EBUS_13	P1013	LUAD	mLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	EBUS_15	P1015	LUAD	mLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	EBUS_19	P1019	LUAD	mLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	EBUS_51	P1051	LUAD	mLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LN_01	P2001	LUAD	nLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LN_02	P2002	LUAD	nLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LN_03	P2003	LUAD	nLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LN_04	P2004	LUAD	nLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LN_05	P2005	LUAD	nLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LN_06	P2006	LUAD	nLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LN_07	P2007	LUAD	nLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LN_08	P2008	LUAD	nLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LN_11	P2011	LUAD	nLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	LN_12	P2012	LUAD	nLN	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	EFFUSION_06	P1006	LUAD	PE	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	EFFUSION_11	P1011	LUAD	PE	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	EFFUSION_12	P1012	LUAD	PE	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	EFFUSION_13	P1013	LUAD	PE	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	EFFUSION_64	P1064	LUAD	PE	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	NS_02	P3002	LUAD	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	NS_03	P3003	LUAD	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	NS_04	P3004	LUAD	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	NS_06	P3006	LUAD	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	NS_07	P3007	LUAD	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	NS_12	P3012	LUAD	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	NS_13	P3013	LUAD	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	NS_16	P3016	LUAD	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	NS_17	P3017	LUAD	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE131907	NS_19	P3019	LUAD	BrM	scRNA-seq	10x 3prime v2	unsorted	primary	GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz|GSE131907_Lung_Cancer_cell_annotation.txt.gz
GSE202371	GB01	GB01	Glioma	Glioma	scRNA-seq	10x	unsorted	supporting	GSM6112133_GB01.counts.tsv.gz|GSM6112133_GB01.cellname.list.txt.gz
GSE202371	GB02	GB02	Glioma	Glioma	scRNA-seq	10x	unsorted	supporting	GSM6112134_GB02.counts.tsv.gz|GSM6112134_GB02.cellname.list.txt.gz
GSE202371	GB03	GB03	Glioma	Glioma	scRNA-seq	10x	unsorted	supporting	GSM6112135_GB03.counts.tsv.gz|GSM6112135_GB03.cellname.list.txt.gz
GSE202371	GB04	GB04	Glioma	Glioma	scRNA-seq	10x	unsorted	supporting	GSM6112136_GB04.counts.tsv.gz|GSM6112136_GB04.cellname.list.txt.gz
GSE202371	LC01	LC01	LUAD	BrM	scRNA-seq	10x	unsorted	primary	GSM6112137_LC01.counts.tsv.gz|GSM6112137_LC01.cellname.list.txt.gz
GSE202371	LC02	LC02	LUAD	BrM	scRNA-seq	10x	unsorted	primary	GSM6112138_LC02.counts.tsv.gz|GSM6112138_LC02.cellname.list.txt.gz
GSE202371	LC03	LC03	LUAD	BrM	scRNA-seq	10x	unsorted	primary	GSM6112139_LC03.counts.tsv.gz|GSM6112139_LC03.cellname.list.txt.gz
GSE202371	LC04	LC04	LUAD	BrM	scRNA-seq	10x	unsorted	primary	GSM6112140_LC04.counts.tsv.gz|GSM6112140_LC04.cellname.list.txt.gz
GSE202371	LC05	LC05	LUAD	BrM	scRNA-seq	10x	unsorted	primary	GSM6112141_LC05.counts.tsv.gz|GSM6112141_LC05.cellname.list.txt.gz
GSE202371	LC06	LC06	LUAD	BrM	scRNA-seq	10x	unsorted	primary	GSM6112142_LC06.counts.tsv.gz|GSM6112142_LC06.cellname.list.txt.gz
GSE202371	LC07	LC07	LUAD	BrM	scRNA-seq	10x	unsorted	primary	GSM6112143_LC07.counts.tsv.gz|GSM6112143_LC07.cellname.list.txt.gz
GSE202371	LC08	LC08	LUAD	BrM	scRNA-seq	10x	unsorted	primary	GSM6112144_LC08.counts.tsv.gz|GSM6112144_LC08.cellname.list.txt.gz
GSE202371	LC09	LC09	LUAD	BrM	scRNA-seq	10x	unsorted	primary	GSM6112145_LC09.counts.tsv.gz|GSM6112145_LC09.cellname.list.txt.gz
GSE202371	LC10	LC10	LUAD	BrM	scRNA-seq	10x	unsorted	primary	GSM6112146_LC10.counts.tsv.gz|GSM6112146_LC10.cellname.list.txt.gz
GSE234832	BRBMET2	BRBMET2	Breast	BrM	scRNA-seq	10x	unsorted	primary	GSM7475324_BRBMET2.barcodes.tsv.gz|GSM7475324_BRBMET2.features.tsv.gz|GSM7475324_BRBMET2.matrix.mtx.gz
GSE234832	BRBMET3	BRBMET3	Breast	BrM	scRNA-seq	10x	unsorted	primary	GSM7475325_BRBMET3.barcodes.tsv.gz|GSM7475325_BRBMET3.features.tsv.gz|GSM7475325_BRBMET3.matrix.mtx.gz
GSE234832	BRBMET87	BRBMET87	Breast	BrM	scRNA-seq	10x	unsorted	primary	GSM7475326_BRBMET87.barcodes.tsv.gz|GSM7475326_BRBMET87.features.tsv.gz|GSM7475326_BRBMET87.matrix.mtx.gz
GSE234832	LUBMET7	LUBMET7	Lung_unspecified	BrM	scRNA-seq	10x	unsorted	primary	GSM7475327_LUBMET7.barcodes.tsv.gz|GSM7475327_LUBMET7.features.tsv.gz|GSM7475327_LUBMET7.matrix.mtx.gz
GSE234832	LUBMET1	LUBMET1	Lung_unspecified	Adjacent	scRNA-seq	10x	unsorted	supporting	GSM7475328_LUBMET1.barcodes.tsv.gz|GSM7475328_LUBMET1.features.tsv.gz|GSM7475328_LUBMET1.matrix.mtx.gz
GSE248388	primBM1	NA	Unknown	BrM	scRNA-seq	10x	unsorted	descriptive-only	GSM7912862_barcodes-primBM1.tsv.gz|GSM7912862_features-primBM1.tsv.gz|GSM7912862_matrix-primBM1.mtx.gz
GSE248388	primBM2	NA	Unknown	BrM	scRNA-seq	10x	unsorted	descriptive-only	GSM7912863_barcodes-primBM2.tsv.gz|GSM7912863_features-primBM2.tsv.gz|GSM7912863_matrix-primBM2.mtx.gz
GSE248388	neoBM	NA	Unknown	BrM	scRNA-seq	10x	unsorted	descriptive-only	GSM7912864_barcodes-neoBM.tsv.gz|GSM7912864_features-neoBM.tsv.gz|GSM7912864_matrix-neoBM.mtx.gz
GSE254379	Human brain metastasis from lung cancer	GSM8041245	Lung_unspecified	BrM	scRNA-seq	NA	unsorted	primary	GSM8041245_barcodes_S1.tsv.gz|GSM8041245_features_S1.tsv.gz|GSM8041245_matrix_S1.mtx.gz
GSE254379	Human brain metastasis from breast cancer	GSM8041246	Breast	BrM	scRNA-seq	NA	unsorted	primary	GSM8041246_barcodes_S2.tsv.gz|GSM8041246_features_S2.tsv.gz|GSM8041246_matrix_S2.mtx.gz
GSE328575	PID003_TP1_T1_1_1	PID003	RCC	Primary	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE328575	PID005_TM1_T1_1_1	PID005	RCC	BrM	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE328575	PID008_TP1_T1_1_1	PID008	RCC	Primary	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE328575	PID019_TP1_T1_1_1	PID019	RCC	Primary	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE328575	PID020_TP1_T1_1_1	PID020	RCC	Primary	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE328575	PID021_TM1_T1_1_1	PID021	RCC	Extracranial	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE328575	PID022_TM1_T1_1_1	PID022	RCC	Extracranial	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE328575	PID023_TP1_T1_1_1	PID023	RCC	Primary	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE328575	PID024_TP1_T1_1_1	PID024	RCC	Primary	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE328575	PID025_TM1_T1_1_1	PID025	RCC	Extracranial	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE328575	PID026_TP1_T1_1_1	PID026	RCC	Primary	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE328575	PID027_TP1_T1_1_1	PID027	RCC	Primary	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE328575	PID028_TP1_T1_1_1	PID028	RCC	Primary	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE328575	PID029_TP1_T1_1_1	PID029	RCC	Primary	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE328575	PID030_TM1_T1_1_1	PID030	RCC	BrM	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE328575	PID031_TM1_T1_1_1	PID031	RCC	BrM	scRNA-seq	NA	unsorted	primary	GSE328575_sce.rds
GSE200218	MBM01_sc	MBM01	Melanoma	BrM	scRNA-seq	10x	CD45_fractionated	primary	GSM6022251_MBM01_sc_CD45pos_barcodes.tsv.gz|GSM6022251_MBM01_sc_CD45pos_features.tsv.gz|GSM6022251_MBM01_sc_CD45pos_matrix.mtx.gz
GSE200218	MBM02_sc	MBM02	Melanoma	BrM	scRNA-seq	10x	CD45_fractionated	primary	GSM6022252_MBM02_sc_CD45neg_barcodes.tsv.gz|GSM6022252_MBM02_sc_CD45neg_features.tsv.gz|GSM6022252_MBM02_sc_CD45neg_matrix.mtx.gz|GSM6022252_MBM02_sc_CD45pos_barcodes.tsv.gz|GSM6022252_MBM02_sc_CD45pos_features.tsv.gz|GSM6022252_MBM02_sc_CD45pos_matrix.mtx.gz
GSE200218	MBM03_sc	MBM03	Melanoma	BrM	scRNA-seq	10x	CD45_fractionated	primary	GSM6022253_MBM03_sc_CD45neg_barcodes.tsv.gz|GSM6022253_MBM03_sc_CD45neg_features.tsv.gz|GSM6022253_MBM03_sc_CD45neg_matrix.mtx.gz|GSM6022253_MBM03_sc_CD45pos_barcodes.tsv.gz|GSM6022253_MBM03_sc_CD45pos_features.tsv.gz|GSM6022253_MBM03_sc_CD45pos_matrix.mtx.gz
GSE200218	MBM04_sc	MBM04	Melanoma	BrM	scRNA-seq	10x	CD45_fractionated	primary	GSM6022254_MBM04_sc_CD45neg_barcodes.tsv.gz|GSM6022254_MBM04_sc_CD45neg_features.tsv.gz|GSM6022254_MBM04_sc_CD45neg_matrix.mtx.gz|GSM6022254_MBM04_sc_CD45pos_barcodes.tsv.gz|GSM6022254_MBM04_sc_CD45pos_features.tsv.gz|GSM6022254_MBM04_sc_CD45pos_matrix.mtx.gz
GSE200218	MBM05_sc	MBM05	Melanoma	BrM	scRNA-seq	10x	CD45_fractionated	primary	GSM6022255_MBM05_sc_CD45neg_barcodes.tsv.gz|GSM6022255_MBM05_sc_CD45neg_features.tsv.gz|GSM6022255_MBM05_sc_CD45neg_matrix.mtx.gz|GSM6022255_MBM05_sc_CD45pos_barcodes.tsv.gz|GSM6022255_MBM05_sc_CD45pos_features.tsv.gz|GSM6022255_MBM05_sc_CD45pos_matrix.mtx.gz
GSE200218	MBM05_sn	MBM05	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022256_MBM05_sn_barcodes.tsv.gz|GSM6022256_MBM05_sn_features.tsv.gz|GSM6022256_MBM05_sn_matrix.mtx.gz
GSE200218	MBM06_sn	MBM06	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022257_MBM06_sn_barcodes.tsv.gz|GSM6022257_MBM06_sn_features.tsv.gz|GSM6022257_MBM06_sn_matrix.mtx.gz
GSE200218	MBM07_sn	MBM07	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022258_MBM07_sn_barcodes.tsv.gz|GSM6022258_MBM07_sn_features.tsv.gz|GSM6022258_MBM07_sn_matrix.mtx.gz
GSE200218	MBM08_sn	MBM08	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022259_MBM08_sn_barcodes.tsv.gz|GSM6022259_MBM08_sn_features.tsv.gz|GSM6022259_MBM08_sn_matrix.mtx.gz
GSE200218	MBM09_sn	MBM09	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022260_MBM09_sn_barcodes.tsv.gz|GSM6022260_MBM09_sn_features.tsv.gz|GSM6022260_MBM09_sn_matrix.mtx.gz
GSE200218	MBM10_sn	MBM10	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022261_MBM10_sn_barcodes.tsv.gz|GSM6022261_MBM10_sn_features.tsv.gz|GSM6022261_MBM10_sn_matrix.mtx.gz
GSE200218	MBM11_sn	MBM11	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022262_MBM11_sn_barcodes.tsv.gz|GSM6022262_MBM11_sn_features.tsv.gz|GSM6022262_MBM11_sn_matrix.mtx.gz
GSE200218	MBM12_sn	MBM12	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022263_MBM12_sn_barcodes.tsv.gz|GSM6022263_MBM12_sn_features.tsv.gz|GSM6022263_MBM12_sn_matrix.mtx.gz
GSE200218	MBM13_sn	MBM13	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022264_MBM13_sn_barcodes.tsv.gz|GSM6022264_MBM13_sn_features.tsv.gz|GSM6022264_MBM13_sn_matrix.mtx.gz
GSE200218	MBM14_sn	MBM14	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022265_MBM14_sn_barcodes.tsv.gz|GSM6022265_MBM14_sn_features.tsv.gz|GSM6022265_MBM14_sn_matrix.mtx.gz
GSE200218	MBM15_sn	MBM15	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022266_MBM15_sn_barcodes.tsv.gz|GSM6022266_MBM15_sn_features.tsv.gz|GSM6022266_MBM15_sn_matrix.mtx.gz
GSE200218	MBM16_sn	MBM16	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022267_MBM16_sn_barcodes.tsv.gz|GSM6022267_MBM16_sn_features.tsv.gz|GSM6022267_MBM16_sn_matrix.mtx.gz
GSE200218	MBM17_sn	MBM17	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022268_MBM17_sn_barcodes.tsv.gz|GSM6022268_MBM17_sn_features.tsv.gz|GSM6022268_MBM17_sn_matrix.mtx.gz
GSE200218	MBM18_sn	MBM18	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022269_MBM18_sn_barcodes.tsv.gz|GSM6022269_MBM18_sn_features.tsv.gz|GSM6022269_MBM18_sn_matrix.mtx.gz
GSE200218	MBM19_sn	MBM19	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022270_MBM19_sn_barcodes.tsv.gz|GSM6022270_MBM19_sn_features.tsv.gz|GSM6022270_MBM19_sn_matrix.mtx.gz
GSE200218	MBM20_sn	MBM20	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022271_MBM20_sn_barcodes.tsv.gz|GSM6022271_MBM20_sn_features.tsv.gz|GSM6022271_MBM20_sn_matrix.mtx.gz
GSE200218	MBM21_sn	MBM21	Melanoma	BrM	snRNA-seq	10x	unsorted	primary	GSM6022272_MBM21_sn_barcodes.tsv.gz|GSM6022272_MBM21_sn_features.tsv.gz|GSM6022272_MBM21_sn_matrix.mtx.gz
GSE200218	MPM01_sn	MPM01	Melanoma	Extracranial	snRNA-seq	10x	unsorted	primary	GSM6022273_MPM01_sn_barcodes.tsv.gz|GSM6022273_MPM01_sn_features.tsv.gz|GSM6022273_MPM01_sn_matrix.mtx.gz
GSE200218	MPM02_sn	MPM02	Melanoma	Extracranial	snRNA-seq	10x	unsorted	primary	GSM6022274_MPM02_sn_barcodes.tsv.gz|GSM6022274_MPM02_sn_features.tsv.gz|GSM6022274_MPM02_sn_matrix.mtx.gz
GSE200218	MPM04_sn	MPM04	Melanoma	Extracranial	snRNA-seq	10x	unsorted	primary	GSM6022275_MPM04_sn_barcodes.tsv.gz|GSM6022275_MPM04_sn_features.tsv.gz|GSM6022275_MPM04_sn_matrix.mtx.gz
GSE200218	MPM05_sn	MPM05	Melanoma	Extracranial	snRNA-seq	10x	unsorted	primary	GSM6022276_MPM05_sn_barcodes.tsv.gz|GSM6022276_MPM05_sn_features.tsv.gz|GSM6022276_MPM05_sn_matrix.mtx.gz
GSE200218	MPM06_sn	MPM06	Melanoma	Extracranial	snRNA-seq	10x	unsorted	primary	GSM6022277_MPM06_sn_barcodes.tsv.gz|GSM6022277_MPM06_sn_features.tsv.gz|GSM6022277_MPM06_sn_matrix.mtx.gz
GSE200218	MPM07_sn	MPM07	Melanoma	Extracranial	snRNA-seq	10x	unsorted	primary	GSM6022278_MPM07_sn_barcodes.tsv.gz|GSM6022278_MPM07_sn_features.tsv.gz|GSM6022278_MPM07_sn_matrix.mtx.gz
GSE200218	MPM08_sn	MPM08	Melanoma	Extracranial	snRNA-seq	10x	unsorted	primary	GSM6022279_MPM08_sn_barcodes.tsv.gz|GSM6022279_MPM08_sn_features.tsv.gz|GSM6022279_MPM08_sn_matrix.mtx.gz
GSE200218	MPM09_sn	MPM09	Melanoma	Extracranial	snRNA-seq	10x	unsorted	primary	GSM6022280_MPM09_sn_barcodes.tsv.gz|GSM6022280_MPM09_sn_features.tsv.gz|GSM6022280_MPM09_sn_matrix.mtx.gz
GSE200218	MPM10_sn	MPM10	Melanoma	Extracranial	snRNA-seq	10x	unsorted	primary	GSM6022281_MPM10_sn_barcodes.tsv.gz|GSM6022281_MPM10_sn_features.tsv.gz|GSM6022281_MPM10_sn_matrix.mtx.gz
GSE200218	MPM11_sn	MPM11	Melanoma	Extracranial	snRNA-seq	10x	unsorted	primary	GSM6022282_MPM11_sn_barcodes.tsv.gz|GSM6022282_MPM11_sn_features.tsv.gz|GSM6022282_MPM11_sn_matrix.mtx.gz
GSE223499	NSCLC_BM01	BM_1	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957590_NSCLC_PA001_sn_barcodes.tsv.gz|GSM6957590_NSCLC_PA001_sn_features.tsv.gz|GSM6957590_NSCLC_PA001_sn_matrix.mtx.gz
GSE223499	NSCLC_BM02	BM_2	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957591_NSCLC_PA004_sn_barcodes.tsv.gz|GSM6957591_NSCLC_PA004_sn_features.tsv.gz|GSM6957591_NSCLC_PA004_sn_matrix.mtx.gz
GSE223499	NSCLC_BM03	BM_3	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957592_NSCLC_PA005_sn_barcodes.tsv.gz|GSM6957592_NSCLC_PA005_sn_features.tsv.gz|GSM6957592_NSCLC_PA005_sn_matrix.mtx.gz
GSE223499	NSCLC_BM04	BM_4	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957593_NSCLC_PA019_sn_barcodes.tsv.gz|GSM6957593_NSCLC_PA019_sn_features.tsv.gz|GSM6957593_NSCLC_PA019_sn_matrix.mtx.gz
GSE223499	NSCLC_BM05	BM_5	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957594_NSCLC_PA025_sn_barcodes.tsv.gz|GSM6957594_NSCLC_PA025_sn_features.tsv.gz|GSM6957594_NSCLC_PA025_sn_matrix.mtx.gz
GSE223499	NSCLC_BM06	BM_6	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957595_NSCLC_PA034_sn_barcodes.tsv.gz|GSM6957595_NSCLC_PA034_sn_features.tsv.gz|GSM6957595_NSCLC_PA034_sn_matrix.mtx.gz
GSE223499	NSCLC_BM07	BM_7	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957596_NSCLC_PA042_sn_barcodes.tsv.gz|GSM6957596_NSCLC_PA042_sn_features.tsv.gz|GSM6957596_NSCLC_PA042_sn_matrix.mtx.gz
GSE223499	NSCLC_BM08	BM_8	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957597_NSCLC_PA043_sn_barcodes.tsv.gz|GSM6957597_NSCLC_PA043_sn_features.tsv.gz|GSM6957597_NSCLC_PA043_sn_matrix.mtx.gz
GSE223499	NSCLC_BM09	BM_9	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957598_NSCLC_PA048_sn_barcodes.tsv.gz|GSM6957598_NSCLC_PA048_sn_features.tsv.gz|GSM6957598_NSCLC_PA048_sn_matrix.mtx.gz
GSE223499	NSCLC_BM10	BM_10	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957599_NSCLC_PA054_sn_barcodes.tsv.gz|GSM6957599_NSCLC_PA054_sn_features.tsv.gz|GSM6957599_NSCLC_PA054_sn_matrix.mtx.gz
GSE223499	NSCLC_BM11	BM_11	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957600_NSCLC_PA056_sn_barcodes.tsv.gz|GSM6957600_NSCLC_PA056_sn_features.tsv.gz|GSM6957600_NSCLC_PA056_sn_matrix.mtx.gz
GSE223499	NSCLC_BM12	BM_12	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957601_NSCLC_PA060_sn_barcodes.tsv.gz|GSM6957601_NSCLC_PA060_sn_features.tsv.gz|GSM6957601_NSCLC_PA060_sn_matrix.mtx.gz
GSE223499	NSCLC_BM13	BM_13	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957602_NSCLC_PA067_sn_barcodes.tsv.gz|GSM6957602_NSCLC_PA067_sn_features.tsv.gz|GSM6957602_NSCLC_PA067_sn_matrix.mtx.gz
GSE223499	NSCLC_BM14	BM_14	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957603_NSCLC_PA068_sn_barcodes.tsv.gz|GSM6957603_NSCLC_PA068_sn_features.tsv.gz|GSM6957603_NSCLC_PA068_sn_matrix.mtx.gz
GSE223499	NSCLC_BM15	BM_15	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957604_NSCLC_PA070_sn_barcodes.tsv.gz|GSM6957604_NSCLC_PA070_sn_features.tsv.gz|GSM6957604_NSCLC_PA070_sn_matrix.mtx.gz
GSE223499	NSCLC_BM16	BM_16	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957605_NSCLC_PA072_sn_barcodes.tsv.gz|GSM6957605_NSCLC_PA072_sn_features.tsv.gz|GSM6957605_NSCLC_PA072_sn_matrix.mtx.gz
GSE223499	NSCLC_BM17	BM_17	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957606_NSCLC_PA076_sn_barcodes.tsv.gz|GSM6957606_NSCLC_PA076_sn_features.tsv.gz|GSM6957606_NSCLC_PA076_sn_matrix.mtx.gz
GSE223499	NSCLC_BM18	BM_18	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957607_NSCLC_PA080_sn_barcodes.tsv.gz|GSM6957607_NSCLC_PA080_sn_features.tsv.gz|GSM6957607_NSCLC_PA080_sn_matrix.mtx.gz
GSE223499	NSCLC_BM19	BM_19	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957608_NSCLC_PA104_sn_barcodes.tsv.gz|GSM6957608_NSCLC_PA104_sn_features.tsv.gz|GSM6957608_NSCLC_PA104_sn_matrix.mtx.gz
GSE223499	NSCLC_BM20	BM_20	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957609_NSCLC_PA125_sn_barcodes.tsv.gz|GSM6957609_NSCLC_PA125_sn_features.tsv.gz|GSM6957609_NSCLC_PA125_sn_matrix.mtx.gz
GSE223499	NSCLC_BM21	BM_21	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957610_NSCLC_PA141_sn_barcodes.tsv.gz|GSM6957610_NSCLC_PA141_sn_features.tsv.gz|GSM6957610_NSCLC_PA141_sn_matrix.mtx.gz
GSE223499	NSCLC_PT01	PT_1	NSCLC	Primary	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957611_NSCLC_N254_sn_barcodes.tsv.gz|GSM6957611_NSCLC_N254_sn_features.tsv.gz|GSM6957611_NSCLC_N254_sn_matrix.mtx.gz
GSE223499	NSCLC_PT02	PT_2	NSCLC	Primary	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957612_NSCLC_N586_sn_barcodes.tsv.gz|GSM6957612_NSCLC_N586_sn_features.tsv.gz|GSM6957612_NSCLC_N586_sn_matrix.mtx.gz
GSE223499	NSCLC_BM22	STK11mut_BM_1	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957613_NSCLC_STK_1_sn_barcodes.tsv.gz|GSM6957613_NSCLC_STK_1_sn_features.tsv.gz|GSM6957613_NSCLC_STK_1_sn_matrix.mtx.gz
GSE223499	NSCLC_BM23	STK11mut_BM_2	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957614_NSCLC_STK_3_sn_barcodes.tsv.gz|GSM6957614_NSCLC_STK_3_sn_features.tsv.gz|GSM6957614_NSCLC_STK_3_sn_matrix.mtx.gz
GSE223499	NSCLC_BM24	STK11mut_BM_3	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957615_NSCLC_STK_5dot1_sn_barcodes.tsv.gz|GSM6957615_NSCLC_STK_5dot1_sn_features.tsv.gz|GSM6957615_NSCLC_STK_5dot1_sn_matrix.mtx.gz
GSE223499	NSCLC_BM25	STK11mut_BM_4	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957616_NSCLC_STK_5dot2_sn_barcodes.tsv.gz|GSM6957616_NSCLC_STK_5dot2_sn_features.tsv.gz|GSM6957616_NSCLC_STK_5dot2_sn_matrix.mtx.gz
GSE223499	NSCLC_BM26	STK11mut_BM_5	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957617_NSCLC_STK_14_sn_barcodes.tsv.gz|GSM6957617_NSCLC_STK_14_sn_features.tsv.gz|GSM6957617_NSCLC_STK_14_sn_matrix.mtx.gz
GSE223499	NSCLC_BM27	STK11mut_BM_6	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957618_NSCLC_STK_18_sn_barcodes.tsv.gz|GSM6957618_NSCLC_STK_18_sn_features.tsv.gz|GSM6957618_NSCLC_STK_18_sn_matrix.mtx.gz
GSE223499	NSCLC_PT03	STK11mut_PT_1	NSCLC	Primary	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957619_NSCLC_STK_2_sn_barcodes.tsv.gz|GSM6957619_NSCLC_STK_2_sn_features.tsv.gz|GSM6957619_NSCLC_STK_2_sn_matrix.mtx.gz
GSE223499	NSCLC_PT04	STK11mut_PT_2	NSCLC	Primary	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957620_NSCLC_STK_15_sn_barcodes.tsv.gz|GSM6957620_NSCLC_STK_15_sn_features.tsv.gz|GSM6957620_NSCLC_STK_15_sn_matrix.mtx.gz
GSE223499	NSCLC_PT05	STK11mut_PT_3	NSCLC	Primary	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957621_NSCLC_STK_20_sn_barcodes.tsv.gz|GSM6957621_NSCLC_STK_20_sn_features.tsv.gz|GSM6957621_NSCLC_STK_20_sn_matrix.mtx.gz
GSE223499	NSCLC_PT06	STK11mut_PT_4	NSCLC	Primary	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957622_NSCLC_STK_21_sn_barcodes.tsv.gz|GSM6957622_NSCLC_STK_21_sn_features.tsv.gz|GSM6957622_NSCLC_STK_21_sn_matrix.mtx.gz
GSE223499	NSCLC_PT07	STK11mut_PT_5	NSCLC	Primary	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957623_NSCLC_STK_22dot2_sn_barcodes.tsv.gz|GSM6957623_NSCLC_STK_22dot2_sn_features.tsv.gz|GSM6957623_NSCLC_STK_22dot2_sn_matrix.mtx.gz
GSE223499	NSCLC_BM29	KRASmut_BM_2	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957625_NSCLC_KRAS_6_sn_barcodes.tsv.gz|GSM6957625_NSCLC_KRAS_6_sn_features.tsv.gz|GSM6957625_NSCLC_KRAS_6_sn_matrix.mtx.gz
GSE223499	NSCLC_BM30	KRASmut_BM_3	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957626_NSCLC_KRAS_7_sn_barcodes.tsv.gz|GSM6957626_NSCLC_KRAS_7_sn_features.tsv.gz|GSM6957626_NSCLC_KRAS_7_sn_matrix.mtx.gz
GSE223499	NSCLC_BM31	KRASmut_BM_4	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957627_NSCLC_KRAS_8_sn_barcodes.tsv.gz|GSM6957627_NSCLC_KRAS_8_sn_features.tsv.gz|GSM6957627_NSCLC_KRAS_8_sn_matrix.mtx.gz
GSE223499	NSCLC_BM32	KRASmut_BM_5	NSCLC	BrM	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957628_NSCLC_KRAS_17_sn_barcodes.tsv.gz|GSM6957628_NSCLC_KRAS_17_sn_features.tsv.gz|GSM6957628_NSCLC_KRAS_17_sn_matrix.mtx.gz
GSE223499	NSCLC_PT08	KRASmut_BM_6	NSCLC	Primary	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957629_NSCLC_KRAS_10_sn_barcodes.tsv.gz|GSM6957629_NSCLC_KRAS_10_sn_features.tsv.gz|GSM6957629_NSCLC_KRAS_10_sn_matrix.mtx.gz
GSE223499	NSCLC_PT09	KRASmut_BM_7	NSCLC	Primary	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957630_NSCLC_KRAS_11_sn_barcodes.tsv.gz|GSM6957630_NSCLC_KRAS_11_sn_features.tsv.gz|GSM6957630_NSCLC_KRAS_11_sn_matrix.mtx.gz
GSE223499	NSCLC_PT10	KRASmut_BM_8	NSCLC	Primary	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957631_NSCLC_KRAS_12_sn_barcodes.tsv.gz|GSM6957631_NSCLC_KRAS_12_sn_features.tsv.gz|GSM6957631_NSCLC_KRAS_12_sn_matrix.mtx.gz
GSE223499	NSCLC_PT11	KRASmut_BM_9	NSCLC	Primary	snRNA-seq	10x 5prime v1.1/v2	unsorted	primary	GSM6957632_NSCLC_KRAS_13_sn_barcodes.tsv.gz|GSM6957632_NSCLC_KRAS_13_sn_features.tsv.gz|GSM6957632_NSCLC_KRAS_13_sn_matrix.mtx.gz
GSE256490	GSM8101569	TL_patient5	NA	TL	scRNA-seq	10x	unsorted	primary	GSM8101569_TL_10-10-2019_unsorted_matrix.mtx.gz|GSM8101569_TL_10-10-2019_unsorted_features.tsv.gz|GSM8101569_TL_10-10-2019_unsorted_barcodes.tsv.gz
GSE256490	GSM8101570	TL_patient6	NA	TL	scRNA-seq	10x	unsorted	primary	GSM8101570_TL_27-01-2020_unsorted_3pr_v3_matrix.mtx.gz|GSM8101570_TL_27-01-2020_unsorted_3pr_v3_features.tsv.gz|GSM8101570_TL_27-01-2020_unsorted_3pr_v3_barcodes.tsv.gz
GSE256490	GSM8101571	TL_patient7	NA	TL	scRNA-seq	10x	unsorted	primary	GSM8101571_Combined_White_GreyPia_WhiteGreyPia_03-11-2020_Unsorted_3pr_v3_matrix.mtx.gz|GSM8101571_Combined_White_GreyPia_WhiteGreyPia_03-11-2020_Unsorted_3pr_v3_features.tsv.gz|GSM8101571_Combined_White_GreyPia_WhiteGreyPia_03-11-2020_Unsorted_3pr_v3_barcodes.tsv.gz
GSE256490	GSM8101572	TL_patient8	NA	TL	scRNA-seq	10x	unsorted	primary	GSM8101572_TLE_White-matter_Unsorted_3pr_v3_matrix.mtx.gz|GSM8101572_TLE_White-matter_Unsorted_3pr_v3_features.tsv.gz|GSM8101572_TLE_White-matter_Unsorted_3pr_v3_barcodes.tsv.gz
GSE256490	GSM8101573	TL_patient8	NA	TL	scRNA-seq	10x	unsorted	primary	GSM8101573_TLE_Grey-matter_Unsorted_3pr_v3_matrix.mtx.gz|GSM8101573_TLE_Grey-matter_Unsorted_3pr_v3_features.tsv.gz|GSM8101573_TLE_Grey-matter_Unsorted_3pr_v3_barcodes.tsv.gz
GSE256490	GSM8101574	TL_patient8	NA	TL	scRNA-seq	10x	unsorted	primary	GSM8101574_TLE_Grey-White-Interface_Unsorted_3pr_v3_matrix.mtx.gz|GSM8101574_TLE_Grey-White-Interface_Unsorted_3pr_v3_features.tsv.gz|GSM8101574_TLE_Grey-White-Interface_Unsorted_3pr_v3_barcodes.tsv.gz
GSE256490	GSM8101587	MET_patient3	Lung_unspecified	BrM	scRNA-seq	10x	unsorted	primary	GSM8101587_Metastasis-Breast_unsorted_190924_matrix.mtx.gz|GSM8101587_Metastasis-Breast_unsorted_190924_features.tsv.gz|GSM8101587_Metastasis-Breast_unsorted_190924_barcodes.tsv.gz
GSE256490	GSM8101588	MET_patient4	Lung_unspecified	BrM	scRNA-seq	10x	unsorted	primary	GSM8101588_metastasis_23-10-19_unsorted_matrix.mtx.gz|GSM8101588_metastasis_23-10-19_unsorted_features.tsv.gz|GSM8101588_metastasis_23-10-19_unsorted_barcodes.tsv.gz
GSE256490	GSM8101589	MET_patient5	Lung_unspecified	BrM	scRNA-seq	10x	unsorted	primary	GSM8101589_Metastasis_25-02-2020_unsorted_3pr_v3_matrix.mtx.gz|GSM8101589_Metastasis_25-02-2020_unsorted_3pr_v3_features.tsv.gz|GSM8101589_Metastasis_25-02-2020_unsorted_3pr_v3_barcodes.tsv.gz
GSE357868	RDS_METADATA_REQUIRED	NA	NA	BrM	scRNA-seq	NA	metadata_pending	primary	GSE357868_scRNAseq_annotated_obj.rds
GSE140393	GSM4160577	GSE140393_lib1	NA	TLE	scRNA-seq	10x	unsorted	descriptive-only	GSM4160577_CL37Kmatrix.mtx.gz|GSM4160577_CL37Kfeatures.tsv.gz|GSM4160577_CL37Kbarcodes.tsv.gz
GSE140393	GSM4160578	GSE140393_lib2	NA	TLE	scRNA-seq	10x	unsorted	descriptive-only	GSM4160578_CL48Kmatrix.mtx.gz|GSM4160578_CL48Kfeatures.tsv.gz|GSM4160578_CL48Kbarcodes.tsv.gz
GSE140393	GSM4160579	GSE140393_lib3	NA	TLE	scRNA-seq	10x	unsorted	descriptive-only	GSM4160579_172matrix.mtx.gz|GSM4160579_172features.tsv.gz|GSM4160579_172barcodes.tsv.gz
GSE140393	GSM4160580	GSE140393_lib4	NA	TLE	scRNA-seq	10x	unsorted	descriptive-only	GSM4160580_441matrix.mtx.gz|GSM4160580_441features.tsv.gz|GSM4160580_441barcodes.tsv.gz
GSE140393	GSM4160581	GSE140393_lib5	NA	TLE	scRNA-seq	10x	unsorted	descriptive-only	GSM4160581_476matrix.mtx.gz|GSM4160581_476features.tsv.gz|GSM4160581_476barcodes.tsv.gz
GSE188545	HC1	HC1	NA	MTG	snRNA-seq	10x 3prime v3	unsorted	primary	GSM5685293_HC14MTG_barcodes.tsv.gz|GSM5685293_HC14MTG_genes.tsv.gz|GSM5685293_HC14MTG_matrix.mtx.gz
GSE188545	HC2	HC2	NA	MTG	snRNA-seq	10x 3prime v3	unsorted	primary	GSM5685294_HC19MTG_barcodes.tsv.gz|GSM5685294_HC19MTG_genes.tsv.gz|GSM5685294_HC19MTG_matrix.mtx.gz
GSE188545	HC3	HC3	NA	MTG	snRNA-seq	10x 3prime v3	unsorted	primary	GSM5685295_HC35MTG_barcodes.tsv.gz|GSM5685295_HC35MTG_genes.tsv.gz|GSM5685295_HC35MTG_matrix.mtx.gz
GSE188545	HC4	HC4	NA	MTG	snRNA-seq	10x 3prime v3	unsorted	primary	GSM5685296_HC03MTG_barcodes.tsv.gz|GSM5685296_HC03MTG_genes.tsv.gz|GSM5685296_HC03MTG_matrix.mtx.gz
GSE188545	HC5	HC5	NA	MTG	snRNA-seq	10x 3prime v3	unsorted	primary	GSM5685297_HC07MTG_barcodes.tsv.gz|GSM5685297_HC07MTG_genes.tsv.gz|GSM5685297_HC07MTG_matrix.mtx.gz
GSE188545	HC6	HC6	NA	MTG	snRNA-seq	10x 3prime v3	unsorted	primary	GSM5685298_HC37MTG_barcodes.tsv.gz|GSM5685298_HC37MTG_genes.tsv.gz|GSM5685298_HC37MTG_matrix.mtx.gz
GSE243292	Brain, Normal, sample 1	GSM7782916	NA	DLPFC	snRNA-seq	NA	unsorted	supporting	GSE243292_ADsnRNAseq_GEO.h5ad.gz
GSE243292	Brain, Normal, sample 2	GSM7782917	NA	DLPFC	snRNA-seq	NA	unsorted	supporting	GSE243292_ADsnRNAseq_GEO.h5ad.gz", colClasses = "character")
spatial = read.delim(text = "dataset	sample_id	patient_id	histology	tissue_site	modality	file_path
GSE179572	GSM5420749	15	LUAD	BrM	Visium	GSM5420749_filtered_feature_bc_matrix.h5|GSM5420749_spatial.tar.gz
GSE179572	GSM5420750	16	Melanoma	BrM	Visium	GSM5420750_filtered_feature_bc_matrix.h5|GSM5420750_spatial.tar.gz
GSE179572	GSM5420751	19	LUAD	BrM	Visium	GSM5420751_filtered_feature_bc_matrix.h5|GSM5420751_spatial.tar.gz
GSE179572	GSM5420752	24	RCC	BrM	Visium	GSM5420752_filtered_feature_bc_matrix.h5|GSM5420752_spatial.tar.gz
GSE179572	GSM5420753	26	Breast	BrM	Visium	GSM5420753_filtered_feature_bc_matrix.h5|GSM5420753_spatial.tar.gz
GSE179572	GSM5420754	27	LUAD	BrM	Visium	GSM5420754_filtered_feature_bc_matrix.h5|GSM5420754_spatial.tar.gz
GSE320505	GSM9544605	NA	Breast	BrM	Visium	GSM9544605_BBM_USC_5_1_HPT_filtered_feature_bc_matrix.h5|GSM9544605_BBM_USC_5_1_HPT_tissue_positions.csv.gz
GSE320505	GSM9544606	NA	Lung_unspecified	BrM	Visium	GSM9544606_LBM_RIH_2_HPT_filtered_feature_bc_matrix.h5|GSM9544606_LBM_RIH_2_HPT_tissue_positions.csv.gz
GSE320505	GSM9544607	NA	Lung_unspecified	BrM	Visium	GSM9544607_LBM_RIH_3_HPT_filtered_feature_bc_matrix.h5|GSM9544607_LBM_RIH_3_HPT_tissue_positions.csv.gz
GSE320505	GSM9544608	NA	Lung_unspecified	BrM	Visium	GSM9544608_LBM_USC_2_1_HPT_filtered_feature_bc_matrix.h5|GSM9544608_LBM_USC_2_1_HPT_tissue_positions.csv.gz
GSE200278	GSM6025935	MBM05	Melanoma	BrM	Slide-seq	GSM6025935_MBM05_rep1_slide_raw_counts.csv.gz|GSM6025935_MBM05_rep1_slide_spatial_info.csv.gz
GSE200278	GSM6025936	MBM05	Melanoma	BrM	Slide-seq	GSM6025936_MBM05_rep2_slide_raw_counts.csv.gz|GSM6025936_MBM05_rep2_slide_spatial_info.csv.gz
GSE200278	GSM6025937	MBM05	Melanoma	BrM	Slide-seq	GSM6025937_MBM05_rep3_slide_raw_counts.csv.gz|GSM6025937_MBM05_rep3_slide_spatial_info.csv.gz
GSE200278	GSM6025938	MBM06	Melanoma	BrM	Slide-seq	GSM6025938_MBM06_slide_raw_counts.csv.gz|GSM6025938_MBM06_slide_spatial_info.csv.gz
GSE200278	GSM6025939	MBM07	Melanoma	BrM	Slide-seq	GSM6025939_MBM07_slide_raw_counts.csv.gz|GSM6025939_MBM07_slide_spatial_info.csv.gz
GSE200278	GSM6025940	MBM08	Melanoma	BrM	Slide-seq	GSM6025940_MBM08_slide_raw_counts.csv.gz|GSM6025940_MBM08_slide_spatial_info.csv.gz
GSE200278	GSM6025941	MBM11	Melanoma	BrM	Slide-seq	GSM6025941_MBM11_rep1_slide_raw_counts.csv.gz|GSM6025941_MBM11_rep1_slide_spatial_info.csv.gz
GSE200278	GSM6025942	MBM11	Melanoma	BrM	Slide-seq	GSM6025942_MBM11_rep2_slide_raw_counts.csv.gz|GSM6025942_MBM11_rep2_slide_spatial_info.csv.gz
GSE200278	GSM6025943	MBM11	Melanoma	BrM	Slide-seq	GSM6025943_MBM11_rep3_slide_raw_counts.csv.gz|GSM6025943_MBM11_rep3_slide_spatial_info.csv.gz
GSE200278	GSM6025944	MBM13	Melanoma	BrM	Slide-seq	GSM6025944_MBM13_slide_raw_counts.csv.gz|GSM6025944_MBM13_slide_spatial_info.csv.gz
GSE200278	GSM6025945	MBM18	Melanoma	BrM	Slide-seq	GSM6025945_MBM18_slide_raw_counts.csv.gz|GSM6025945_MBM18_slide_spatial_info.csv.gz
GSE200278	GSM6025946	MPM01	Melanoma	Extracranial	Slide-seq	GSM6025946_ECM01_rep1_slide_raw_counts.csv.gz|GSM6025946_ECM01_rep1_slide_spatial_info.csv.gz
GSE200278	GSM6025947	MPM01	Melanoma	Extracranial	Slide-seq	GSM6025947_ECM01_rep2_slide_raw_counts.csv.gz|GSM6025947_ECM01_rep2_slide_spatial_info.csv.gz
GSE200278	GSM6025948	MPM06	Melanoma	Extracranial	Slide-seq	GSM6025948_ECM06_slide_raw_counts.csv.gz|GSM6025948_ECM06_slide_spatial_info.csv.gz
GSE200278	GSM6025949	MPM08	Melanoma	Extracranial	Slide-seq	GSM6025949_ECM08_slide_raw_counts.csv.gz|GSM6025949_ECM08_slide_spatial_info.csv.gz
GSE200278	GSM6025950	MPM10	Melanoma	Extracranial	Slide-seq	GSM6025950_ECM10_slide_raw_counts.csv.gz|GSM6025950_ECM10_slide_spatial_info.csv.gz
GSE223501	GSM6957676	PA019	NSCLC	BrM	Slide-seq	GSM6957676_NSCLC_PA019_slideseq_counts.csv.gz|GSM6957676_NSCLC_PA019_slideseq_coords.csv.gz
GSE223501	GSM6957677	PA025	NSCLC	BrM	Slide-seq	GSM6957677_NSCLC_PA025_slideseq_counts.csv.gz|GSM6957677_NSCLC_PA025_slideseq_coords.csv.gz
GSE223501	GSM6957678	PA054	NSCLC	BrM	Slide-seq	GSM6957678_NSCLC_PA054_slideseq_counts.csv.gz|GSM6957678_NSCLC_PA054_slideseq_coords.csv.gz
GSE223501	GSM6957679	PA056	NSCLC	BrM	Slide-seq	GSM6957679_NSCLC_PA056_slideseq_counts.csv.gz|GSM6957679_NSCLC_PA056_slideseq_coords.csv.gz
GSE223501	GSM6957680	N254	NSCLC	Primary	Slide-seq	GSM6957680_NSCLC_N254_slideseq_counts.csv.gz|GSM6957680_NSCLC_N254_slideseq_coords.csv.gz
GSE223501	GSM6957681	N586	NSCLC	Primary	Slide-seq	GSM6957681_NSCLC_N586_slideseq_counts.csv.gz|GSM6957681_NSCLC_N586_slideseq_coords.csv.gz
GSE223501	GSM6957682	STK_14	NSCLC	BrM	Slide-seq	GSM6957682_NSCLC_STK_14_slideseq_counts.csv.gz|GSM6957682_NSCLC_STK_14_slideseq_coords.csv.gz
GSE223501	GSM6957683	STK_18	NSCLC	BrM	Slide-seq	GSM6957683_NSCLC_STK_18_slideseq_counts.csv.gz|GSM6957683_NSCLC_STK_18_slideseq_coords.csv.gz
GSE223501	GSM6957684	STK_15	NSCLC	Primary	Slide-seq	GSM6957684_NSCLC_STK_15_slideseq_counts.csv.gz|GSM6957684_NSCLC_STK_15_slideseq_coords.csv.gz
GSE223501	GSM6957685	STK_20	NSCLC	Primary	Slide-seq	GSM6957685_NSCLC_STK_20_slideseq_counts.csv.gz|GSM6957685_NSCLC_STK_20_slideseq_coords.csv.gz
GSE223501	GSM6957686	STK22dot2	NSCLC	Primary	Slide-seq	GSM6957686_NSCLC_STK22dot2_slideseq_counts.csv.gz|GSM6957686_NSCLC_STK22dot2_slideseq_coords.csv.gz
GSE223501	GSM6957687	KRAS_10	NSCLC	Primary	Slide-seq	GSM6957687_NSCLC_KRAS_10_slideseq_counts.csv.gz|GSM6957687_NSCLC_KRAS_10_slideseq_coords.csv.gz
GSE223501	GSM6957688	KRAS_11	NSCLC	Primary	Slide-seq	GSM6957688_NSCLC_KRAS_11_slideseq_counts.csv.gz|GSM6957688_NSCLC_KRAS_11_slideseq_coords.csv.gz
GSE223501	GSM6957689	KRAS_12	NSCLC	Primary	Slide-seq	GSM6957689_NSCLC_KRAS_12_slideseq_counts.csv.gz|GSM6957689_NSCLC_KRAS_12_slideseq_coords.csv.gz", colClasses = "character")
expected = read.delim(text = "dataset	card_libraries	card_patients
GSE186344	16	15
GSE291804	9	8
GSE131907	58	44
GSE202371	14	NA
GSE234832	5	NA
GSE248388	3	NA
GSE254379	2	NA
GSE328575	16	NA
GSE200218	32	31
GSE324453	28	26
GSE223499	42	NA
GSE256490	9	7
GSE357868	8	NA
GSE140393	5	NA
GSE188545	6	6
GSE243292	2	2")
archives = c("GSE202371", "GSE234832", "GSE248388", "GSE254379",
             unique(spatial$dataset))
stopifnot(all(setdiff(expected$dataset, "GSE324453") %in% c(single_cell_download$accession, "GSE188545")),
          all(unique(spatial$dataset) %in% download$accession),
          !anyDuplicated(samples[c("dataset", "sample_id")]))

samples$patient_relation_unverified = samples$dataset %in% c("GSE248388", "GSE140393", "GSE357868")
samples$author_doublets_present = samples$dataset == "GSE357868"
samples$object_n_cells = NA_integer_
pending = samples$dataset == "GSE357868"
if (!pilot || length(composition_path)) {
  stopifnot(length(composition_path) == 1L)
  composition = read.delim(composition_path, colClasses = "character")
  stopifnot(all(composition$adjacent_normal == "FALSE"),
            all(composition$glioma == "FALSE"))
  composition$n_cells = as.integer(composition$n_cells)
  libraries = aggregate(n_cells ~ object_sample_id + sample + sample_type, composition, sum)
  histology_counts = table(libraries$sample_type)
  stopifnot(nrow(libraries) == 8L, !anyDuplicated(libraries$object_sample_id),
            identical(unname(as.integer(histology_counts[c("Breast", "Melanoma", "Thyroid")])),
                      c(3L, 4L, 1L)),
            with(libraries, sum(object_sample_id == "22204" & sample == "Thyroid" &
                                  n_cells == 6819L)) == 1L)
  stride = samples[rep(which(pending), nrow(libraries)), ]
  stride$sample_id = stride$patient_id = libraries$object_sample_id
  stride$histology = libraries$sample_type
  stride$sort_status = "unsorted"
  stride$role = ifelse(stride$histology == "Thyroid", "descriptive-only", "primary")
  stride$object_n_cells = libraries$n_cells
  samples = rbind(samples[!pending, ], stride)
}

check = list()
for (dataset in expected$dataset) {
  group = samples[samples$dataset == dataset, ]
  ref = expected[expected$dataset == dataset, ]
  n_patients = length(unique(na.omit(group$patient_id[!group$patient_relation_unverified])))
  unmapped = sum(is.na(group$patient_id))
  unverified = sum(group$patient_relation_unverified)
  stride_pending = dataset == "GSE357868" && !length(composition_path)
  observed_libraries = if (stride_pending) NA_integer_ else nrow(group)
  if (dataset == "GSE357868") {
    observed_libraries = if (stride_pending) NA_integer_ else sum(group$tissue_site == "BrM")
  }
  cards = if (dataset %in% c("GSE256490", "GSE357868", "GSE140393")) {
    "R7; dataset absent from supplied A/B cards"
  } else {
    "A/B dataset cards and sample tables"
  }
  if (dataset %in% c("GSE256490", "GSE248388", "GSE140393", "GSE357868")) {
    cards = paste("G.1–4;", cards)
  }
  if (dataset %in% c("GSE324453", "GSE357868")) {
    cards = paste("I.1/I.2;", cards)
  }
  check[[dataset]] = data.frame(
    dataset, manifest_libraries = observed_libraries, card_libraries = ref$card_libraries,
    manifest_patients_with_id = n_patients, card_patients = ref$card_patients,
    libraries_without_patient_id = unmapped, libraries_patient_relation_unverified = unverified,
    source = cards,
    status = if (stride_pending) "RDS_SAMPLE_SPLIT_REQUIRED"
      else if (dataset == "GSE324453") "DROP_NO_RAW_INTEGER_COUNTS"
      else if (dataset == "GSE357868") "PATIENT_RELATION_UNVERIFIED_AUTHOR_DOUBLETS_PRESENT"
      else if (unverified) "PATIENT_RELATION_UNVERIFIED_DESCRIPTIVE_ONLY"
      else if (unmapped) "PATIENT_MAP_INCOMPLETE"
      else if (observed_libraries != ref$card_libraries ||
               (!is.na(ref$card_patients) && n_patients != ref$card_patients)) "COUNT_DISCREPANCY"
      else if (is.na(ref$card_patients)) "CARD_PATIENT_TOTAL_UNAVAILABLE" else "MATCH"
  )
}
check = do.call(rbind, check)

for (kind in c("sample", "spatial")) {
  tab = if (kind == "sample") samples else spatial
  for (i in seq_len(nrow(tab))) {
    dataset = tab$dataset[i]
    files = strsplit(tab$file_path[i], "|", fixed = TRUE)[[1]]
    if (!length(files)) stop("Missing archived file name: ", dataset, " ", tab$sample_id[i])
    remote_files = download$file_name[download$accession == dataset]
    primary = file.path(project_data, dataset, files)
    remote = file.path(data_root, dataset, files)
    if (dataset %in% archives) {
      archive = file.path(data_root, dataset, paste0(dataset, "_RAW.tar"))
      local_archive = file.path(project_data, dataset, basename(archive))
      if (file.exists(local_archive)) archive = local_archive
      paths = paste0(archive, "::", files)
    } else {
      paths = ifelse(files %in% remote_files, remote, primary)
      paths[file.exists(primary)] = primary[file.exists(primary)]
    }
    tab$file_path[i] = paste(paths, collapse = "|")
  }
  if (kind == "sample") samples = tab else spatial = tab
}
if (pilot) {
  samples = samples[(samples$dataset == "GSE186344" & samples$sample_id == "GSM5645891_Breast_1") |
                    (samples$dataset == "GSE188545" & samples$sample_id == "HC1"), ]
  stopifnot(nrow(samples) == 2L)
}
tables = list(sample_manifest.tsv = samples, manifest_vs_cards_check.tsv = check,
              spatial_manifest.tsv = spatial)
for (name in names(tables)) {
  path = file.path(output_dir, name)
  write.table(tables[[name]], path, sep = "\t", row.names = FALSE, quote = FALSE)
  saved = read.delim(path)
  stopifnot(identical(dim(saved), dim(tables[[name]])), file.info(path)$size > 0)
  cat("READBACK", path, nrow(saved), ncol(saved), file.info(path)$size, "bytes\n")
}
print(check[, c("dataset", "manifest_libraries", "card_libraries", "manifest_patients_with_id",
                "card_patients", "libraries_without_patient_id", "status")], row.names = FALSE)
