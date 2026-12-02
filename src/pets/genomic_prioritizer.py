
import os, pickle, logging, re, json
import pandas as pd
import numpy as np
from py_exp_calc.exp_calc import get_rank_metrics

logger = logging.getLogger(__name__)

def parse_hgnc_data():
    base_path = os.path.dirname(__file__) 
    hgnc_path = os.path.join(base_path, "external_data", "hgnc_complete_set.txt")

    df = pd.read_csv(hgnc_path, sep="\t", dtype={"omim_id": str, "entrez_id":str})

    df = df.rename(columns={
        "hgnc_id": "hgnc_id",
        "symbol": "gene_symbol",
        "ensembl_gene_id": "ensembl_id",
        "entrez_id": "entrez_id",
        "refseq_accession": "refseq_accession",
        "prev_symbol": "previous_symbol_raw",
    })

    df["prev_symbols"] = df["previous_symbol_raw"].fillna("").apply(
        lambda x: [s.strip('"') for s in x.split("|")] if x else []
    )

    return df[["hgnc_id", "gene_symbol", "ensembl_id", "entrez_id", "refseq_accession", "prev_symbols"]]



class GenomicPrioritizer:
    identifier_map = parse_hgnc_data()
    gene_identifiers = ["gene_symbol", "ensembl_id"]

    def __init__(self):
        self.patient2variant_results = {} # rank    score   chromosome  start   end ref alt
        self.patient2gene_results = {} # rank   score   gene_symbol gene_identifier(ensbl)
        self.priot_type = ["gene", "variant"]
        self.identifier_translator = {}
        self.quant_features_idx = {}
        self.qual_features_idx = {}
        self.possible_mois = [] # Possible values: "AD", "AR", "XLD", "XLR", "MT", "unknown"
        self.desired_moi = "unknown" # Possible values: "AD", "AR", "XLD", "XLR", "MT", "unknown"
        self.gene_whitelist = []
        self.variant_whitelist = []

    def load_identifier_tanslator(self, source_id, target_id):
        self.identifier_translator[(source_id, target_id)] = {}
        for _, row in type(self).identifier_map[[source_id, target_id]].iterrows():
            self.identifier_translator[(source_id, target_id)][row[source_id]] = row[target_id]

    def get_combined_results(self, type="gene"):
        if type not in self.priot_type:
            raise ValueError(f"Invalid type: {type}. Must be one of {self.priot_type}")

        common_results, quant_idx_per_patient, qual_idx_per_patient = self.get_common_results(type)
        
        for i, df in enumerate(common_results.values()):
            # add a column with the key
            df["pat_number"] = i

        # Concatenate only common columns
        combined_df = pd.concat([df for df in common_results.values()], ignore_index=True)
        quant_idx = next(iter(quant_idx_per_patient.values()))
        qual_idx = next(iter(qual_idx_per_patient.values()))
        return combined_df, quant_idx, qual_idx
    
    def get_common_results(self, type):
        if type == "gene":
            results_dict = self.patient2gene_results
            first_feat = ["rank", "score", "gene_symbol", "ensembl_id"]
        elif type == "variant":
            results_dict = self.patient2variant_results
            first_feat = ["rank", "score", "varId", "contigName", "start", "end", "ref", "alt"]

        dfs = list(results_dict.values())
        print("the keys are: ", results_dict.keys())
        print(f"Number of patients: {len(dfs)}")
        common_cols = set(dfs[0].columns)
        for df in dfs[1:]:
            common_cols &= set(df.columns)
        common_cols = list(common_cols)

        quant_features = list(self.quant_features_idx.values())[0]
        quant_features = [dfs[0].columns[i] for i in quant_features if dfs[0].columns[i] in common_cols] if quant_features else []
        qual_features = list(self.qual_features_idx.values())[0]
        qual_features = [dfs[0].columns[i] for i in qual_features if dfs[0].columns[i] in common_cols] if qual_features else []
        common_results = {patient: result[first_feat+quant_features+qual_features] for patient, result in results_dict.items()}
        # Now we obtain the indexes
        final_idx = len(first_feat)
        quant_idx = None
        qual_idx = None
        if quant_features:
            quant_idx = list(range(final_idx, final_idx + len(quant_features)))
            final_idx += len(quant_features)
        if qual_features:
            qual_idx = list(range(final_idx, final_idx + len(qual_features)))
        quant_idx_per_patient = {patient: quant_idx for patient in results_dict.keys()}
        qual_idx_per_patient = {patient: qual_idx for patient in results_dict.keys()}

        return common_results, quant_idx_per_patient, qual_idx_per_patient

    def post_process_results_genes(self, raw_results_dir, write_tmp=None, read_tmp=False):
        raise NotImplementedError("To implement this method")

    def post_process_results_variants(self, raw_results_dir, write_tmp=None, read_tmp=False):
        raise NotImplementedError("To implement this method")
    
    def filter_results(self, benchmark_type="variant"):
        if benchmark_type == "variant":
            for patient, df in self.patient2variant_results.items():

                ids = ( df["varId"].astype(str))

                df = df[ids.isin(self.variant_whitelist)].reset_index(drop=True)

                ranking_metrics = get_rank_metrics(
                    df["score"].tolist(),
                    df["varId"].tolist()
                )
                ranking_map = {row[0]: row[3] for row in ranking_metrics}
                df["rank"] = df["varId"].map(ranking_map)

                self.patient2variant_results[patient] = df

        elif benchmark_type == "gene":
            for patient, df in self.patient2gene_results.items():

                df = df[df["gene_symbol"].isin(self.gene_whitelist)].reset_index(drop=True)

                ranking_metrics = get_rank_metrics(
                    df["score"].tolist(),
                    df["gene_symbol"].tolist()
                )
                ranking_map = {row[0]: row[3] for row in ranking_metrics}
                df["rank"] = df["gene_symbol"].map(ranking_map)

                self.patient2gene_results[patient] = df

    def deduplicate_results(self, df, result_type="gene"):
        id_columns = {
            "gene": "gene_symbol",
            "variant": "varId"
        }

        if result_type not in id_columns:
            raise ValueError(f"Invalid result type: {result_type}")

        id_col = id_columns[result_type]

        df = df.copy()

        df["score"] = pd.to_numeric(df["score"])
        print(df.head())
        df["rank"] = pd.to_numeric(df["rank"])

        df = (
            df.sort_values(
                by=["score", "rank"],
                ascending=[False, True]
            )
            .drop_duplicates(subset=[id_col], keep="first")
            .reset_index(drop=True)
        )
        print("The df final is : ", df.head())

        return df

    def update_ranking(self, data, score="score", id_col="varIdUniq", default_rank=None):
        ranking = get_rank_metrics(data[score], data[id_col])
        ranking_dict = {row[0]: row[3] for row in ranking}
        new_ranking = [ranking_dict.get(candidate, default_rank) for candidate in data[id_col]]
        return new_ranking



class DefaultGenomicPrioritizer(GenomicPrioritizer):

    def post_process_results_genes(self, raw_results_dir, write_tmp=None, read_tmp=False):
        print("")
        pass

    def post_process_results_variants(self, raw_results_dir, write_tmp=None, read_tmp=False):
        print("")
        pass

class Phen2GenePrioritizer(GenomicPrioritizer):

    def __init__(self):
        super().__init__() 
        self.priot_type = ["gene"] 
        self.quant_features_idx = {}
        self.qual_features_idx = {}

    def post_process_results_genes(self, raw_results_dir, write_tmp=None, read_tmp=False):
        """
        Post-process the gene results from the raw results directory.
        """
        files = os.listdir(raw_results_dir)
        if write_tmp: os.makedirs(write_tmp, exist_ok=True)
        for f in files:
            # Load the data
            f = os.path.basename(f)
            f_name = os.path.splitext(f)[0]
            if read_tmp:
                with open(os.path.join(raw_results_dir, f), 'rb') as pf:
                    self.patient2gene_results[f_name] = pickle.load(pf)
            else:
                df = pd.read_csv(os.path.join(raw_results_dir, f), sep="\t")
                self.patient2gene_results[f_name] = df
                # Process the data
                self.patient2gene_results[f_name] = self.get_result_gene(df, rank=0, gene={"gene_symbol": 1}, score=3, quali_feature=[4], quant_feature=[])
                self.patient2gene_results[f_name] = self.deduplicate_results(self.patient2gene_results[f_name], result_type="gene")
                # Save the processed data
                if write_tmp:
                    with open(os.path.join(write_tmp, f+"_processed"), 'wb') as pf:
                        pickle.dump(self.patient2gene_results[f_name], pf)
                
            self.quant_features_idx[f_name] = None
            self.qual_features_idx[f_name] = [4]
    
    def get_result_gene(self, df, rank=0, gene={"gene_symbol": 1}, score=3, quali_feature=[4], quant_feature=[]):
        """
        Process the data from the raw results directory.
        """
        processed_data = pd.DataFrame()
        processed_data["rank"] = df.iloc[:, rank]
        processed_data["score"] = df.iloc[:, score]
        for key, value in gene.items():
            processed_data[key] = df.iloc[:, value]
        self.load_identifier_tanslator("gene_symbol", "ensembl_id")
        processed_data["ensembl_id"] = [
            self.identifier_translator[("gene_symbol", "ensembl_id")].get(row, None)
            for row in processed_data["gene_symbol"]
        ]
        processed_data["rank"] = self.update_ranking(processed_data, score="score", id_col="gene_symbol")
        colnames = df.columns.values.tolist()
        for feature in quali_feature:
            processed_data[colnames[feature]] = df.iloc[:, feature]
        pass
    
        return processed_data
    

class GadoPrioritizer(GenomicPrioritizer):

    def __init__(self):
        super().__init__() 
        self.priot_type = ["gene"] 
        self.quant_features_idx = {}
        self.qual_features_idx = {}

    def post_process_results_genes(self, raw_results_dir, write_tmp=None, read_tmp=False):
        """
        Post-process the gene results from the raw results directory.
        """
        files = os.listdir(raw_results_dir)
        if write_tmp: os.makedirs(write_tmp, exist_ok=True)
        for f in files:
            # Load the data
            f = os.path.basename(f)
            f_name = os.path.splitext(f)[0]
            if read_tmp:
                with open(os.path.join(raw_results_dir, f), 'rb') as pf:
                    self.patient2gene_results[f_name] = pickle.load(pf)
            else:
                df = pd.read_csv(os.path.join(raw_results_dir, f), sep="\t")
                self.patient2gene_results[f_name] = df
                # Process the data
                self.patient2gene_results[f_name] = self.get_result_gene(df, rank=2, gene={"gene_symbol": 1, "ensembl_id":0}, score=3, quali_feature=list(range(4,len(df.columns.values))), quant_feature=[])
                self.patient2gene_results[f_name] = self.deduplicate_results(self.patient2gene_results[f_name], result_type="gene")
                # Save the processed data
                if write_tmp:
                    with open(os.path.join(write_tmp, f+"_processed"), 'wb') as pf:
                        pickle.dump(self.patient2gene_results[f_name], pf)
            self.qual_features_idx[f_name] = None
            self.quant_features_idx[f_name] = list(range(4,self.patient2gene_results[f_name].shape[1]))

    def get_result_gene(self, df, rank=0, gene={"gene_symbol": 1}, score=3, quali_feature=[4], quant_feature=[]):
        """
        Process the data from the raw results directory.
        """
        processed_data = pd.DataFrame()
        processed_data["rank"] = df.iloc[:, rank]
        processed_data["score"] = df.iloc[:, score]
        for key, value in gene.items():
            processed_data[key] = df.iloc[:, value]
        colnames = df.columns.values.tolist()
        for feature in quali_feature:
            processed_data[colnames[feature]] = df.iloc[:, feature]
        pass
        processed_data["rank"] = self.update_ranking(processed_data, score="score", id_col="gene_symbol")
    
        return processed_data
    
class PhenogeniusPrioritizer(GenomicPrioritizer):

    def __init__(self):
        super().__init__() 
        self.priot_type = ["gene"] 
        self.quant_features_idx = {}
        self.qual_features_idx = {}

    def post_process_results_genes(self, raw_results_dir, write_tmp=None, read_tmp=False):
        """
        Post-process the gene results from the raw results directory.
        """
        files = os.listdir(raw_results_dir)
        if write_tmp: os.makedirs(write_tmp, exist_ok=True)
        for f in files:
            # Load the data
            f = os.path.basename(f)
            f_name = os.path.splitext(f)[0]
            if read_tmp:
                with open(os.path.join(raw_results_dir, f), 'rb') as pf:
                    self.patient2gene_results[f_name] = pickle.load(pf)
            else:
                df = pd.read_csv(os.path.join(raw_results_dir, f), sep="\t")
                self.patient2gene_results[f_name] = df
                self.patient2gene_results[f_name] = self.get_result_gene(df, rank=2, gene={"gene_symbol": 1}, score=3)
                self.patient2gene_results[f_name] = self.deduplicate_results(self.patient2gene_results[f_name], result_type="gene")
                if write_tmp:
                    with open(os.path.join(write_tmp, f+"_processed"), 'wb') as pf:
                        pickle.dump(self.patient2gene_results[f_name], pf)
            self.quant_features_idx[f_name] = list(range(4,self.patient2gene_results[f_name].shape[1]-1))
            self.qual_features_idx[f_name] = [self.patient2gene_results[f_name].shape[1]-1]
    
    def _get_hpos_scores(self, row, col=4):
        pattern = r"'\s*([^']*?)\s*'\s*:\s*([0-9.]+)"
        matches = re.findall(pattern, row[col])
        hpos = []
        scores = []
        if not matches:
            return hpos, scores
        else:
            for hpo, score in matches:
                hpo = hpo.strip()
                scores.append(score)
                hpos.append(hpo)
        return hpos, scores

    def get_hpo_table(self, row):
        hpos, scores = self._get_hpos_scores(row, "hpo_implicated")
        hpo_description, _ = self._get_hpos_scores(row, "hpo_description_implicated")
        hpo2desc_score = {}
        for i in range(len(hpos)):
            hpo2desc_score[hpos[i]] = (hpo_description[i], scores[i])
        return hpo2desc_score, set(hpos)

    def get_result_gene(self, df, rank=0, gene={"gene_symbol": 1}, score=3, quali_feature=[], quant_feature=[]):
        """
        Process the data from the raw results directory.
        """
        processed_data = pd.DataFrame()
        processed_data["rank"] = df.iloc[:, rank]
        processed_data["score"] = df.iloc[:, score]
        for key, value in gene.items():
            processed_data[key] = df.iloc[:, value]
        self.load_identifier_tanslator("gene_symbol", "ensembl_id")
        processed_data["ensembl_id"] = [
            self.identifier_translator[("gene_symbol", "ensembl_id")].get(row, None)
            for row in processed_data["gene_symbol"]
        ]
        processed_data["rank"] = self.update_ranking(processed_data, score="score", id_col="gene_symbol")
        rows = df.to_dict(orient="records")
        row2hpo_desc_score = {}
        all_hpos = set()
        for idx, row in enumerate(rows):
            hpo2desc_score, hpos = self.get_hpo_table(row)
            row2hpo_desc_score[idx] = hpo2desc_score
            all_hpos = all_hpos.union(hpos)
        all_hpos = sorted(list(all_hpos))

        hpo_score_table = []
        for idx in range(0,len(rows)):
            hpo_score_row = []
            hpo2desc_score = row2hpo_desc_score[idx]
            for hpo in all_hpos:
                desc_score = hpo2desc_score.get(hpo)
                if desc_score:
                    hpo_score_row.append(desc_score[1])
                else:
                    hpo_score_row.append("0")
            hpo_score_table.append(hpo_score_row)
        
        hpo_features_df = pd.DataFrame(hpo_score_table, columns=all_hpos)
        processed_data = pd.concat([processed_data, hpo_features_df], axis=1)
        processed_data["phenotype_specificity"] = df.iloc[:, 6]
        return processed_data

class AimarrvelPrioritizer(GenomicPrioritizer):

    def __init__(self):
        super().__init__() 
        self.priot_type = ["gene", "variant"] 
        self.quant_features_idx = {}
        self.qual_features_idx = {}
        self.possible_mois = ["AD", "AR", "unknown"]

    def post_process_results_genes(self, raw_results_dir, write_tmp=None, read_tmp=False):
        """
        Post-process the gene results from the raw results directory.
        """
        files = os.listdir(raw_results_dir)
        if write_tmp: os.makedirs(write_tmp, exist_ok=True)
        for f in files:
            f = os.path.basename(f)
            f_name = os.path.splitext(f)[0]
            if read_tmp:
                with open(os.path.join(raw_results_dir, f), 'rb') as pf:
                    self.patient2gene_results[f_name] = pickle.load(pf)
            else:
                file_path = os.path.join(raw_results_dir, f, "prediction", "conf_4Model", "integrated", f"{f}_integrated.csv")
                df = pd.read_csv(file_path, sep=",")
                self.patient2gene_results[f_name] = df
                self.patient2gene_results[f_name] = self.get_result_gene(df)
                self.patient2gene_results[f_name] = self.deduplicate_results(self.patient2gene_results[f_name], result_type="gene")
                if write_tmp:
                    with open(os.path.join(write_tmp, f+"_processed"), 'wb') as pf:
                        pickle.dump(self.patient2gene_results[f_name], pf)
            self.quant_features_idx[f_name] = None
            self.qual_features_idx[f_name] = None

    def get_result_gene(self, df, rank=107, gene={"gene_symbol": 111, "ensemble_id": 112}, score=105, quali_feature=[], quant_feature=[]):
        processed_data = pd.DataFrame()
        processed_data["rank"] = df.iloc[:, rank]
        processed_data["score"] = df.iloc[:, score]
        for key, value in gene.items():
            processed_data[key] = df.iloc[:, value]
        processed_data = processed_data[processed_data["gene_symbol"] != "-"]
        processed_data = processed_data.drop_duplicates() # This part could be controversial
        return processed_data

    def post_process_results_variants(self, raw_results_dir, write_tmp=None, read_tmp=False):
        files = os.listdir(raw_results_dir)
        if write_tmp: os.makedirs(write_tmp, exist_ok=True)
        for f in files:
            f = os.path.basename(f)
            f_name = os.path.splitext(f)[0]
            if read_tmp:
                with open(os.path.join(raw_results_dir, f), 'rb') as pf:
                    self.patient2variant_results[f_name] = pickle.load(pf)
            else:
                if self.desired_moi == "AD" or self.desired_moi == "unknown":
                    # For "unknown" mode, we will use the AD mode as default, since it is the most common mode of inheritance.
                    file_path = os.path.join(raw_results_dir, f, "prediction", "conf_4Model", f"{f}_default_predictions.csv")
                elif self.desired_moi == "AR":
                    file_path = os.path.join(raw_results_dir, f, "prediction", "conf_4Model", f"{f}_recessive_predictions.csv")
                # elif self.desired_moi == "unknown":
                #     file_path = os.path.join(raw_results_dir, f, "prediction", "conf_4Model", "integrated", f"{f}_integrated.csv")

                #self.variantID2gene_symbol = self.load_variantID2gene_symbol(os.path.join(raw_results_dir, f, "prediction", "conf_4Model", "integrated", f"{f}_integrated.csv"))
                if os.path.exists(os.path.join(raw_results_dir, f, "prediction", "final_matrix_expanded", f"{f}.expanded.csv.gz")):
                    self.variantID2gene_symbol = self.load_variantID2gene_symbol(os.path.join(raw_results_dir, f, "prediction", "final_matrix_expanded", f"{f}.expanded.csv.gz"))
                elif os.path.exists(os.path.join(raw_results_dir, f, "prediction", "conf_4Model", "integrated", f"{f}_integrated.csv")):
                    self.variantID2gene_symbol = self.load_variantID2gene_symbol(os.path.join(raw_results_dir, f, "prediction", "conf_4Model", "integrated", f"{f}_integrated.csv"))
                    
                df = pd.read_csv(file_path, sep=",")
                self.patient2variant_results[f_name] = self.get_result_variant(df)
                self.patient2variant_results[f_name] = self.deduplicate_results(self.patient2variant_results[f_name], result_type="variant")
                if write_tmp:
                    with open(os.path.join(write_tmp, f+"_processed"), 'wb') as pf:
                        pickle.dump(self.patient2variant_results[f_name], pf)

            all_columns = self.patient2variant_results[f_name].columns.tolist()
            
            quant_indices = []
            qual_indices = []
            
            for idx, col in enumerate(all_columns):
                if col in ["rank", "score", "varId", "varIdUniq", "contigName", "start", "end", "ref", "alt", "Unnamed: 0", "identifier"]:
                    continue
                
                if pd.api.types.is_numeric_dtype(self.patient2variant_results[f_name][col]):
                    quant_indices.append(idx)
                else:
                    qual_indices.append(idx)
            
            self.quant_features_idx[f_name] = quant_indices if quant_indices else None
            self.qual_features_idx[f_name] = qual_indices if qual_indices else None
            print("The qualitative in AIMARRVEL features are: ", [all_columns[i] for i in qual_indices])
    
    def get_result_variant(self, df):
        if self.desired_moi == "AD" or self.desired_moi == "unknown":
            # For "unknown" mode, we will use the AD mode as default, since it is the most common mode of inheritance.
            return self.get_result_variant_ad(df)
        elif self.desired_moi == "AR":
            return self.get_result_variant_ar(df)

    def get_result_variant_ad(self, df, split_col="_"):
        # For old aimarrvel was "-" but for new aimarrvel is "_"
        processed_data = pd.DataFrame()
        
        null_representations = ['NA', 'nan', 'NaN', 'None', '-', '.']
        df_clean = df.replace(null_representations, np.nan)
        
        for col in df_clean.columns:
            converted_numeric = pd.to_numeric(df_clean[col], errors='coerce')
            
            if not converted_numeric.isna().all():
                processed_data[col] = converted_numeric
            else:
                processed_data[col] = df_clean[col].astype(str).replace(['nan', '<NA>'], '')

        variant_series = df.iloc[:, 0].astype(str)
        split_var = variant_series.str.split(split_col, expand=True)
        
        chrom = split_var[0].astype(str)
        pos = pd.to_numeric(split_var[1], errors='coerce').fillna(0).astype(int)
        ref = split_var[2].fillna('').astype(str)
        alt = split_var[3].fillna('').astype(str)
        
        processed_data["contigName"] = chrom
        i = np.where(ref.str.len() > alt.str.len(), 1, 0) # IMPORTANT: If it is a deletion, we need to adjust the start and end positions by -1, TODO: Ask AIMARRVEL
        processed_data["start"] = pos -i
        processed_data["end"] = (pos + ref.str.len() - 1 -i).astype(int)
        processed_data["ref"] = ref
        processed_data["alt"] = alt
        
        processed_data["varId"] = (
            processed_data["contigName"] + ":" +
            processed_data["start"].astype(str) + ":" +
            processed_data["ref"] + "/" +
            processed_data["alt"]
        )
        processed_data["varIdUniq"] = processed_data["varId"] + processed_data.index.astype(str)

        main_score_col = "predict" if "predict" in df.columns else df.columns[1]
        processed_data["rank"] = self.update_ranking(processed_data, score=main_score_col, id_col="varIdUniq")

        processed_data["score"] = processed_data[main_score_col]
        processed_data["gene_symbol"] = processed_data["varId"].map(self.variantID2gene_symbol)

        fixed_prefix = ["rank", "score", "varId", "varIdUniq", "contigName", "start", "end", "ref", "alt"]
        remaining_cols = [col for col in processed_data.columns if col not in fixed_prefix]
        
        return processed_data[fixed_prefix + remaining_cols]
    
    def get_result_variant_ar(self, df, split_col="_"):
        df_exploded = df.copy()

        var_col_name = df_exploded.columns[0]
        df_exploded[var_col_name] = (
            df_exploded[var_col_name].astype(str).str.split("_")
        )

        df_exploded = df_exploded.explode(var_col_name)

        df_exploded = df_exploded.reset_index(drop=True)

        processed_data = pd.DataFrame()

        null_representations = ["NA", "nan", "NaN", "None", "-", "."]
        df_clean = df_exploded.replace(null_representations, np.nan)

        for col in df_clean.columns:
            converted_numeric = pd.to_numeric(df_clean[col], errors="coerce")

            if not converted_numeric.isna().all():
                processed_data[col] = converted_numeric
            else:
                processed_data[col] = (
                    df_clean[col].astype(str).replace(["nan", "<NA>"], "")
                )

        variant_series = df_exploded.iloc[:, 0].astype(str)
        split_var = variant_series.str.split(split_col, expand=True)

        chrom = split_var[0].astype(str)
        pos = pd.to_numeric(split_var[1], errors="coerce").fillna(0).astype(int)
        ref = split_var[2].fillna("").astype(str)
        alt = split_var[3].fillna("").astype(str)

        processed_data["contigName"] = chrom
        i = np.where(ref.str.len() > alt.str.len(), 1, 0) # IMPORTANT: If it is a deletion, we need to adjust the start and end positions by -1, TODO: Ask AIMARRVEL
        processed_data["start"] = pos -i
        processed_data["end"] = (pos + ref.str.len() - 1 -i).astype(int)
        processed_data["ref"] = ref
        processed_data["alt"] = alt

        processed_data["varId"] = (
            processed_data["contigName"]
            + ":"
            + processed_data["start"].astype(str)
            + ":"
            + processed_data["ref"]
            + "/"
            + processed_data["alt"]
        )
        processed_data["varIdUniq"] = (
            processed_data["varId"] + processed_data.index.astype(str)
        )

        main_score_col = (
            "predict" if "predict" in df_exploded.columns else df_exploded.columns[1]
        )

        processed_data["rank"] = self.update_ranking(processed_data, score=main_score_col, id_col="varIdUniq")
        processed_data["score"] = processed_data[main_score_col]
        processed_data["gene_symbol"] = processed_data["varId"].map(self.variantID2gene_symbol)

        fixed_prefix = [
            "rank",
            "score",
            "varId",
            "varIdUniq",
            "contigName",
            "start",
            "end",
            "ref",
            "alt",
        ]
        remaining_cols = [
            col for col in processed_data.columns if col not in fixed_prefix
        ]

        return processed_data[fixed_prefix + remaining_cols]

    
    def load_variantID2gene_symbol(self, result_file, split_col="_"):
       # is .gz file, we need to use gzip to read it
        df = pd.read_csv(result_file, sep=",", compression='gzip') if result_file.endswith(".gz") else pd.read_csv(result_file, sep="\t")
        
        first_col = df.columns[0]
        variant_series = df[first_col].astype(str)
        split_var = variant_series.str.split(split_col, expand=True)

        chrom = split_var[0].astype(str)
        pos = pd.to_numeric(split_var[1], errors="coerce").fillna(0).astype(int)
        ref = split_var[2].fillna("").astype(str)
        alt = split_var[3].fillna("").astype(str)

        i = np.where(ref.str.len() > alt.str.len(), 1, 0)
        start = pos - i
        end = (pos + ref.str.len() - 1 - i).astype(int)

        df["varId"] = (
            chrom
            + ":"
            + start.astype(str)
            + ":"
            + ref
            + "/"
            + alt
        )

        gene_col = [col for col in df.columns if "geneSymbol" == col]
        gene_col = gene_col[0] if gene_col else df.columns[1]

        null_representations = ["NA", "nan", "NaN", "None", "-", ".", "<NA>"]
        s = df[gene_col].astype(str).str.strip()
        is_null = df[gene_col].isna() | s.isin(null_representations)
        df[gene_col] = s.mask(is_null, df["geneEnsId"])
        df = df.drop_duplicates(subset=["varId"], keep="first")
        return dict(zip(df["varId"], df[gene_col]))

class LiricalPrioritizer(GenomicPrioritizer):

    def __init__(self):
        super().__init__() 
        self.priot_type = ["gene", "variant"] 
        self.quant_features_idx = {}
        self.qual_features_idx = {}
        self.possible_mois = ["unknown"] # Possible values: "AD", "AR", "XLD", "XLR", "MT", "unknown"

    def post_process_results_genes(self, raw_results_dir, write_tmp=None, read_tmp=False):
        """
        Post-process the gene results from the raw results directory.
        """
        files = os.listdir(raw_results_dir)
        if write_tmp: os.makedirs(write_tmp, exist_ok=True)
        for f in files:
            # Load the data
            f = os.path.basename(f)
            f_name = os.path.splitext(f)[0]
            if read_tmp:
                with open(os.path.join(raw_results_dir, f), 'rb') as pf:
                    self.patient2gene_results[f_name] = pickle.load(pf)
            else:
                file_path = os.path.join(raw_results_dir, f)
                header = True
                df = {}
                col_names = []
                with open(file_path) as file:
                    for line in file:
                        if line.startswith("!"): continue
                        line = line.strip().split("\t")
                        if header: 
                            for col in line:
                                col_names.append(col)
                                df[col] = []
                                header = False
                        else:
                            for idx, col in enumerate(col_names):
                                df[col].append(line[idx])
                df = pd.DataFrame.from_dict(df)
                self.patient2gene_results[f_name] = self.get_result_gene(df)
                self.patient2gene_results[f_name] = self.deduplicate_results(self.patient2gene_results[f_name], result_type="gene")
                # Save the processed data
                if write_tmp:
                    with open(os.path.join(write_tmp, f+"_processed"), 'wb') as pf:
                        pickle.dump(self.patient2gene_results[f_name], pf)

            self.quant_features_idx[f_name] = [4,5]
            self.qual_features_idx[f_name] = [6,7]

    def post_process_results_variants(self, raw_results_dir, write_tmp=None, read_tmp=False):
        """
        Post-process the gene results from the raw results directory.
        """
        files = os.listdir(raw_results_dir)
        if write_tmp: os.makedirs(write_tmp, exist_ok=True)
        for f in files:
            # Load the data
            f = os.path.basename(f)
            f_name = os.path.splitext(f)[0]
            if read_tmp:
                with open(os.path.join(raw_results_dir, f), 'rb') as pf:
                    self.patient2variant_results[f_name] = pickle.load(pf)
            else:
                file_path = os.path.join(raw_results_dir, f)
                header = True
                df = {}
                col_names = []
                with open(file_path) as file:
                    for line in file:
                        if line.startswith("!"): continue
                        line = line.strip().split("\t")
                        if header: 
                            for col in line:
                                col_names.append(col)
                                df[col] = []
                                header = False
                        else:
                            for idx, col in enumerate(col_names):
                                df[col].append(line[idx])
                df = pd.DataFrame.from_dict(df)
                self.patient2variant_results[f_name] = self.get_result_variant(df)
                self.patient2variant_results[f_name] = self.deduplicate_results(self.patient2variant_results[f_name], result_type="variant")
                # Save the processed data
                if write_tmp:
                    with open(os.path.join(write_tmp, f+"_processed"), 'wb') as pf:
                        pickle.dump(self.patient2variant_results[f_name], pf)
            self.quant_features_idx[f_name] = [8,9,10]
            self.qual_features_idx[f_name] = [11,12,13,14]

    def get_result_gene(self, df):
        processed_data = pd.DataFrame()
        processed_data["rank"] = df["rank"]
        processed_data["score"] = df["compositeLR"]
        for target in ["gene_symbol", "ensembl_id"]:
            self.load_identifier_tanslator("entrez_id",target)
            processed_data[target] = [
                self.identifier_translator[("entrez_id",target)][row.split(":")[1]]
                for row in df["entrezGeneId"]
            ]
        # processed_data["rank"] = get_rank_metrics(processed_data["score"].tolist(), processed_data["gene_symbol"].tolist())
        processed_data["rank"] = self.update_ranking(processed_data, score="score", id_col="gene_symbol")
        # pretestprob is in a format 1/900 and i need to apply to convet to float

        processed_data["pretestprob"] = df["pretestprob"].apply(lambda x: float(x.split("/")[0])/float(x.split("/")[1]))
        processed_data["posttestprob"] = df["posttestprob"].apply(lambda x: float(x.replace("%","")))
        for feature in ["diseaseName", "diseaseCurie"]:
            processed_data[feature] = df[feature]
        return processed_data
    
    def get_result_variant(self, df):
        cols_of_interset = ["rank", "score", "varId", "contigName", 
                                             "start", "end", "ref", "alt", 
                                             "pathogenicityScore", "pretestprob", 
                                             "posttestprob", "diseaseName", "diseaseCurie", "gene_symbol", "ensembl_id"]
        for target in ["gene_symbol", "ensembl_id"]:
                    self.load_identifier_tanslator("entrez_id",target)
        processed_data ={col: [] for col in cols_of_interset}
        for row in df.to_dict('records'):
            for variant in row["variants"].split(";"):
                variant = variant.strip()
                # Here I decided to match coding and noncoding variants, but of course that could be no a desire
                # For change: (?P<transcript>NM_[\d\.]+)
                # Instead of: (?P<transcript>[A-Z]{2}_[\d\.]+)
                match = re.match(
                    r"(?P<chr>[^\s:]+):(?P<pos>\d+)(?P<ref>[ACGT]+)>(?P<alt>[A-Z*]+)?\s+"
                    r"(?P<transcript>[A-Z]{2}_[\d\.]+)(?::(?P<annotation>.*?))?\s+"
                    r"pathogenicity:(?P<pathogenicity>[\d\.]+)\s+\[(?P<genotype>[0-9./]+)\]",
                    variant
                )
                # if not match:
                #     continue  # o print(f"No match: {variant}")
                var_data = match.groupdict()
                processed_data["rank"].append(float(row["rank"]))
                processed_data["score"].append(float(row["compositeLR"]))
                start = int(var_data["pos"])
                ref = var_data["ref"]
                end = start + len(ref) - 1
                var_id = f"{var_data['chr']}:{start}:{ref}/{var_data['alt']}"
                processed_data["varId"].append(var_id)
                processed_data["contigName"].append(var_data['chr'])
                processed_data["start"].append(start)
                processed_data["end"].append(end)
                processed_data["ref"].append(ref)
                processed_data["alt"].append(var_data["alt"])
                processed_data["pathogenicityScore"].append(float(var_data["pathogenicity"]))
                processed_data["pretestprob"].append(float(row["pretestprob"].split("/")[0])/float(row["pretestprob"].split("/")[1]))
                processed_data["posttestprob"].append(float(row["posttestprob"].replace("%","")))
                for feature in ["diseaseName", "diseaseCurie"]:
                    processed_data[feature].append(row[feature])
                for target in ["gene_symbol", "ensembl_id"]:
                    processed_data[target].append(self.identifier_translator[("entrez_id",target)][row["entrezGeneId"].split(":")[1]])

        processed_data = pd.DataFrame.from_dict(processed_data)
        processed_data = processed_data[[*cols_of_interset]]
        processed_data = self.deduplicate_results(processed_data, result_type="variant")

        # updating ranking with the same ranker system
        processed_data["rank"] = self.update_ranking(processed_data, score="score", id_col="varId")

        return processed_data

class ExomiserPrioritizer(GenomicPrioritizer):

    def __init__(self):
        super().__init__() 
        self.priot_type = ["gene", "variant"] 
        self.quant_features_idx = {}
        self.qual_features_idx = {}
        self.possible_mois = ["AD", "AR", "XLD", "XLR", "MT", "unknown"] # Possible values: "AD", "AR", "XLD", "XLR", "MT", "unknown"

    def post_process_results_genes(self, raw_results_dir, write_tmp=None, read_tmp=False):
        """
        Post-process the gene results from the raw results directory.
        """
        files = os.listdir(raw_results_dir)
        if write_tmp: os.makedirs(write_tmp, exist_ok=True)
        for f in files:
            # Load the data
            f = os.path.basename(f)
            f_name = os.path.splitext(f)[0]
            if read_tmp:
                with open(os.path.join(raw_results_dir, f), 'rb') as pf:
                    self.patient2gene_results[f_name] = pickle.load(pf)
            else:
                json_results = pd.read_csv(os.path.join(raw_results_dir, f), sep="\t")
                with open(os.path.join(raw_results_dir, f)) as file:
                    if f.endswith(".json"):
                        json_results = json.load(file)
                    elif f.endswith(".jsonl"):
                        json_results = [json.loads(line) for line in file if line.strip()]
                self.patient2gene_results[f_name] = self.get_result_gene(json_results)
                self.patient2gene_results[f_name] = self.deduplicate_results(self.patient2gene_results[f_name], result_type="gene")
                # Save the processed data
                if write_tmp:
                    with open(os.path.join(write_tmp, f+"_processed"), 'wb') as pf:
                        pickle.dump(self.patient2gene_results[f_name], pf)
            self.quant_features_idx[f_name] = [4,5,6,7]
            self.qual_features_idx[f_name] = None
    
    def post_process_results_variants(self, raw_results_dir, write_tmp=None, read_tmp=False):
        files = os.listdir(raw_results_dir)
        if write_tmp: os.makedirs(write_tmp, exist_ok=True)
        for f in files:
            # Load the data
            f = os.path.basename(f)
            f_name = os.path.splitext(f)[0]
            if read_tmp:
                with open(os.path.join(raw_results_dir, f), 'rb') as pf:
                    self.patient2variant_results[f_name] = pickle.load(pf)
            else:
                print(f"Processing file: {os.path.join(raw_results_dir, f)}")
                with open(os.path.join(raw_results_dir, f)) as file:
                    if f.endswith(".json"):
                        json_results = json.load(file)
                    elif f.endswith(".jsonl"):
                        json_results = [json.loads(line) for line in file if line.strip()]
                self.patient2variant_results[f_name] = self.get_result_variant(json_results)
                self.patient2variant_results[f_name] = self.deduplicate_results(self.patient2variant_results[f_name], result_type="variant")
                # Save the processed data
                if write_tmp:
                    with open(os.path.join(write_tmp, f+"_processed"), 'wb') as pf:
                        pickle.dump(self.patient2variant_results[f_name], pf)

            df_actual = self.patient2variant_results[f_name]
            all_columns = df_actual.columns.tolist()
            
            quant_indices = []
            qual_indices = []
            
            exclude_cols = ["rank", "score", "varId", "varIdUniq", "contigName", "start", "end", "ref", "alt"]
            
            for idx, col in enumerate(all_columns):
                if col in exclude_cols:
                    continue
                
                if pd.api.types.is_numeric_dtype(df_actual[col]):
                    quant_indices.append(idx)
                else:
                    qual_indices.append(idx)
            
            self.quant_features_idx[f_name] = quant_indices if quant_indices else None
            self.qual_features_idx[f_name] = qual_indices if qual_indices else None

    def get_result_variant(self, json_results):
        data = {"gene_symbol": [], "ensembl_id": [], "score": [], "priorityScore": [], "pValue": [], "hiphive_score": [], "omim_score": [], 
                "gene_variant_score": [], "gene_phenotype_score": [], "AD": [], "AR": [], "XLD": [], "XLR": [], "MT": [],
                "varId": [], "varIdUniq": [], "contigName": [], "start": [], "end": [], "ref": [], "alt": [], "clinvar": [], "acmg": []}
        moi_mapping = {"AD": "AUTOSOMAL_DOMINANT", "AR": "AUTOSOMAL_RECESSIVE", "XLD": "X_DOMINANT", "XLR": "X_RECESSIVE", "MT": "MITOCHONDRIAL", "unknown": "unknown"}
        
        for rank, row in enumerate(json_results):
            if not row.get("combinedScore"): continue
            for variants in row["variantEvaluations"]:
                print(f"Processing variant: {variants['contigName']}:{variants['start']}:{variants['ref']}/{variants['alt']}")
                varId = f"{variants['contigName']}:{variants['start']}:{variants['ref']}/{variants['alt']}"
                compatible_modes = set(variants.get("compatibleInheritanceModes", []))

                if self.desired_moi != "unknown":
                    if moi_mapping.get(self.desired_moi) not in compatible_modes:
                        continue

                for moi, exomiser_moi in moi_mapping.items():
                    if moi != "unknown":
                        data[moi].append(exomiser_moi in compatible_modes)

                # ClinVar
                clinvar = (variants.get("pathogenicityData") or {}).get("clinVarData") or {}
                clinvar_class = clinvar.get("primaryInterpretation")

                data["clinvar"].append(
                    clinvar_class if clinvar_class not in (None, "", "NOT_PROVIDED") else None
                )

                # ACMG
                acmg_classes = set()
                for gene_score in row.get("geneScores") or []:
                    for assignment in gene_score.get("acmgAssignments") or []:
                        v = assignment.get("variantEvaluation") or {}
                        if all(v.get(k) == variants.get(k) for k in ["contigName", "start", "ref", "alt"]):
                            classification = assignment.get("acmgClassification")
                            if classification:
                                acmg_classes.add(classification)

                data["acmg"].append(";".join(sorted(acmg_classes)) if acmg_classes else None)

                for var_feature in ["contigName", "start", "end", "ref", "alt"]: # pathogenicityScore, 'phredScore', 
                    data[var_feature].append(variants[var_feature])
                data["varId"].append(varId)
                data["varIdUniq"].append(varId+str(rank))
                # data['clinVarDataInterpretation'].append(variants['pathogenicityData']['clinVarData']['interpretation'])
                # 'pathogenicityData': {'clinVarData': {'primaryInterpretation': 'LIKELY_BENIGN', 'variantEffect': 'MISSENSE_VARIANT'}}
                # data["gene_variant_score"].append(row["geneScores"][2]["variantScore"])
                # data["gene_phenotype_score"].append(row["geneScores"]["phenotypeScore"])
                data["gene_symbol"].append(row["geneIdentifier"]["geneSymbol"])
                data["ensembl_id"].append(row["geneIdentifier"]["geneId"])
                data["score"].append(row["combinedScore"])
                data["pValue"].append(row["pValue"])
                data["hiphive_score"].append(row["priorityResults"]["HIPHIVE_PRIORITY"].get("score"))
                data["omim_score"].append(row["priorityResults"]["OMIM_PRIORITY"].get("score"))

        data["rank"] = self.update_ranking(data, score="score", id_col="varIdUniq")

        processed_data = pd.DataFrame()
        for key in [
            "rank", "score", "varId", "contigName",
            "start", "end", "ref", "alt", "pValue",
            "hiphive_score", "omim_score",
            "gene_symbol", "ensembl_id",
            "AD", "AR", "XLD", "XLR", "MT",
            "clinvar", "acmg"
        ]:
            processed_data[key] = data[key]
        return processed_data

    def get_result_gene(self, json_results):
        data = {"gene_symbol": [], "ensembl_id": [], "score": [], "priorityScore": [], "pValue": [], "hiphive_score": [], "omim_score": []}
        for rank, row in enumerate(json_results):
            if not row.get("combinedScore"): continue
            data["gene_symbol"].append(row["geneIdentifier"]["geneSymbol"])
            data["ensembl_id"].append(row["geneIdentifier"]["geneId"])
            data["score"].append(row["combinedScore"])
            data["priorityScore"].append(row.get("priorityScore",None))
            data["pValue"].append(row["pValue"])
            data["hiphive_score"].append(row["priorityResults"]["HIPHIVE_PRIORITY"].get("score"))
            data["omim_score"].append(row["priorityResults"]["OMIM_PRIORITY"].get("score"))

        data["rank"] = self.update_ranking(data, score="score", id_col="ensembl_id")

        processed_data = pd.DataFrame()
        for key in ["rank","score","gene_symbol", "ensembl_id", "priorityScore", "pValue", "hiphive_score", "omim_score"]:
            processed_data[key] = data[key]

        return processed_data

class XrarePrioritizer(GenomicPrioritizer):

    def __init__(self):
        super().__init__() 
        self.priot_type = ["gene", "variant"] 
        self.quant_features_idx = {}
        self.qual_features_idx = {}
        self.possible_mois = ["unknown"]

    def post_process_results_genes(self, raw_results_dir, write_tmp=None, read_tmp=False):
        files = [f for f in os.listdir(raw_results_dir)]
        if write_tmp: os.makedirs(write_tmp, exist_ok=True)
        for f in files:
            f_path = os.path.join(raw_results_dir, f)
            f_name = os.path.splitext(f)[0]
            
            if read_tmp:
                with open(os.path.join(write_tmp, f+"_processed"), 'rb') as pf:
                    self.patient2gene_results[f_name] = pickle.load(pf)
            else:
                df_results = pd.read_csv(f_path, sep="\t")
                self.patient2gene_results[f_name] = self.get_result_gene(df_results)
                self.patient2gene_results[f_name] = self.deduplicate_results(self.patient2gene_results[f_name], result_type="gene")
                
                if write_tmp:
                    with open(os.path.join(write_tmp, f+"_processed"), 'wb') as pf:
                        pickle.dump(self.patient2gene_results[f_name], pf)
            
            self.quant_features_idx[f_name] = [4] # acmg_score
            self.qual_features_idx[f_name] = [5] # consequence

    def get_result_gene(self, df):
        data = {
            "gene_symbol": df["symbol"].tolist(),
            "ensembl_id": df["hgnc_id"].tolist(),
            "score": df["xrare_score"].tolist(),
            "acmg_score": df["ACMG_score"].tolist(),
            "consequence": df["Consequence"].tolist()
        }

        data["rank"] = self.update_ranking(data, score="score", id_col="ensembl_id", default_rank=999)

        processed_data = pd.DataFrame(data)
        print("Before deduplication, processed_data shape:", processed_data.shape)
        processed_data = processed_data.sort_values("score", ascending=False).drop_duplicates("ensembl_id")
        print("After deduplication, processed_data shape:", processed_data.shape)

        first_cols = ["gene_symbol", "rank", "score"]
        remaining_cols = [col for col in processed_data.columns if col not in first_cols]
        processed_data = processed_data[first_cols + remaining_cols]
        print("Final processed_data columns:", processed_data.columns.tolist())

        return processed_data

    def post_process_results_variants(self, raw_results_dir, write_tmp=None, read_tmp=False):
        files = [f for f in os.listdir(raw_results_dir) ]
        if write_tmp: os.makedirs(write_tmp, exist_ok=True)
        
        for f in files:
            f_path = os.path.join(raw_results_dir, f)
            f_name = os.path.splitext(f)[0]
            
            if read_tmp:
                with open(os.path.join(write_tmp, f+"_var_processed"), 'rb') as pf:
                    self.patient2variant_results[f_name] = pickle.load(pf)
            else:
                df_results = pd.read_csv(f_path, sep="\t")
                self.patient2variant_results[f_name] = self.get_result_variant(df_results)
                self.patient2variant_results[f_name] = self.deduplicate_results(self.patient2variant_results[f_name], result_type="variant")

                if write_tmp:
                    with open(os.path.join(write_tmp, f+"_var_processed"), 'wb') as pf:
                        pickle.dump(self.patient2variant_results[f_name], pf)

            all_columns = self.patient2variant_results[f_name].columns.tolist()
            
            quant_indices = []
            qual_indices = []
            
            for idx, col in enumerate(all_columns):
                if col in ["rank", "score", "varId", "varIdUniq", "contigName", "start", "end", "ref", "alt", "INFO"]:
                    continue
                
                if pd.api.types.is_numeric_dtype(self.patient2variant_results[f_name][col]):
                    quant_indices.append(idx)
                else:
                    qual_indices.append(idx)
            
            self.quant_features_idx[f_name] = quant_indices if quant_indices else None
            self.qual_features_idx[f_name] = qual_indices if qual_indices else None

    def get_result_variant(self, df):
        processed_data = pd.DataFrame()
        
        null_representations = ['NA', 'nan', 'NaN', 'None', '-', '.']
        df_clean = df.replace(null_representations, np.nan)
        
        for col in df_clean.columns:
            converted_numeric = pd.to_numeric(df_clean[col], errors='coerce')
            
            if not converted_numeric.isna().all():
                processed_data[col] = converted_numeric
            else:
                processed_data[col] = df_clean[col].astype(str).replace(['nan', '<NA>'], '')

        # variant_series = df.iloc[:, 0].astype(str)
        # split_var = variant_series.str.split("-", expand=True)
        
        # chrom = split_var[0].astype(str)
        # pos = pd.to_numeric(split_var[1], errors='coerce').fillna(0).astype(int)
        # ref = split_var[2].fillna('').astype(str)
        # alt = split_var[3].fillna('').astype(str)
        
        processed_data["contigName"] = df["CHROM"].astype(str)
        processed_data["start"] = df["POS"].astype(int)
        processed_data["end"] = df["POS"].astype(int) + df["REF"].str.len() - 1
        processed_data["ref"] = df["REF"].astype(str)
        processed_data["alt"] = df["ALT"].astype(str)
        
        processed_data["varId"] = (
            processed_data["contigName"] + ":" +
            processed_data["start"].astype(str) + ":" +
            processed_data["ref"] + "/" +
            processed_data["alt"]
        )
        processed_data["varIdUniq"] = processed_data["varId"] + processed_data.index.astype(str)

        main_score_col = "xrare_score" if "xrare_score" in df.columns else df.columns[1]


        processed_data["score"] = processed_data[main_score_col]
        processed_data["rank"] = self.update_ranking(processed_data, score="score", id_col="varIdUniq")
        processed_data["gene_symbol"] = df["symbol"].astype(str)

        fixed_prefix = ["rank", "score", "varId", "varIdUniq", "contigName", "start", "end", "ref", "alt"]
        remaining_cols = [col for col in processed_data.columns if col not in fixed_prefix]
        
        return processed_data[fixed_prefix + remaining_cols]

class MetaGenomicPrioritizer:
    def __init__(self, prioritizers):
        self.prioritizers = prioritizers # prioritizer_name -> prioritizer_instance
        # features
        self.feature_gene = {}
        self.feature_variant = {}
        self.feature_quant_idx = {}
        self.feature_qual_idx = {}
        self.feature_columns = []  # columns used as features
        # label
        self.label = {} # Patient -> Positives ids
        # corpus split
        self.train_patients = None
        self.test_patients = None
        # model
        self.model = None
        # Results
        self.patient2variant_results = {} # rank    score  chromosome   start end ref alt
        self.patient2gene_results = {} # rank   score gene_symbol gene_identifier(ensbl)
        self.quant_features_idx = {}
        self.qual_features_idx = {}

    # Feature extraction
    ####################

    def get_features(self, type="gene", dropna=False):
        # Mapping type to attributes
        id_candidates = {"gene": "gene_symbol", "variant": "varId"}
        results_attr = {"gene": "patient2gene_results", "variant": "patient2variant_results"}
        merged_attr = {"gene": "feature_gene", "variant": "feature_variant"}
        features_to_remove = {"gene": ["ensembl_id"], "variant": ["contigName", "start", "end", "ref", "alt"]}

        if type not in id_candidates:
            raise ValueError(f"Invalid type: {type}")

        id_candidate = id_candidates[type]
        results_key = results_attr[type]
        merged_key = merged_attr[type]
        feature_to_remove = features_to_remove[type]

        self.clean_features(results_key, type)
        all_patients = list(getattr(self.prioritizers[list(self.prioritizers.keys())[0]], results_key).keys())
        # Merge per patient
        merged_results = {}
        for patient in all_patients:
            dfs = []
            quantitative_idx = []
            qualitative_idx = []
            n_total_cols = 0
            for name, prioritizer in self.prioritizers.items():
                df = getattr(prioritizer, results_key).get(patient)
                name = name[0]
                if df is None or df.empty:
                    continue

                # Keep only one column for ID + rename the rest with the prioritizer name
                renamed = df.copy()
                print("the df is: ", df.head())
                print("the columns are: ", df.columns.tolist())
                cols_to_rename = [col for col in df.columns if col != id_candidate and col not in feature_to_remove]
                print("the cols to rename are: ", cols_to_rename)
                renamed = renamed[[id_candidate] + cols_to_rename]
                print("the renamed df is: ", renamed.head())
                print([id_candidate] + [f"{col}_{name}" for col in cols_to_rename])
                renamed.columns = [id_candidate] + [f"{col}_{name}" for col in cols_to_rename]
                quantitative_idx.extend([n_total_cols + 1, n_total_cols + 2])
                if prioritizer.quant_features_idx.get(patient): 
                    quantitative_idx.extend([ idx + n_total_cols -len(feature_to_remove) for idx in prioritizer.quant_features_idx[patient]])
                if prioritizer.qual_features_idx.get(patient):
                    qualitative_idx.extend([val + n_total_cols - len(feature_to_remove) for val in prioritizer.qual_features_idx[patient]])
                n_total_cols += len(cols_to_rename)
                dfs.append(renamed)

            if not dfs:
                merged_results[patient] = pd.DataFrame()
                continue

            # Merge all DataFrames on the id_candidate
            merged = dfs[0]
            
            for df in dfs[1:]:
                merged = pd.merge(merged, df, on=id_candidate, how="outer")
            if dropna:
                merged_results[patient] = merged.dropna() # merged
            else:
                merged_results[patient] = merged

            self.feature_qual_idx[patient] = qualitative_idx
            self.feature_quant_idx[patient] = quantitative_idx

        id_candidates = {"gene": "gene_symbol", "variant": "varId"}
        results_attr = {"gene": "patient2gene_results", "variant": "patient2variant_results"}
        merged_attr = {"gene": "feature_gene", "variant": "feature_variant"}
        features_to_remove = {"gene": ["ensembl_id"], "variant": ["contigName", "start", "end", "ref", "alt"]}

        # assign to attribute
        setattr(self, merged_key, merged_results)
    
    def clean_features(self, results_key, type):
        # Obtain results with common columns inside each prioritizer
        for prioritizer in self.prioritizers.values():
            prio_table, quantitative_feature, qualitative_feature = prioritizer.get_common_results(type)
            prioritizer.quant_features_idx = quantitative_feature
            prioritizer.qual_features_idx = qualitative_feature
            setattr(prioritizer, results_key, prio_table)

        # Select just patients with results in all prioritizers.
        prioritizer_names = list(self.prioritizers.keys())
        all_patients = set(getattr(self.prioritizers[prioritizer_names[0]], results_key).keys())
        for prioritizer_name in prioritizer_names[1:]:
            all_patients_for_priotizer = set(getattr(self.prioritizers[prioritizer_name], results_key).keys())
            all_patients = all_patients.intersection(all_patients_for_priotizer)
        all_patients = sorted(list(all_patients))

        # Update with just the common patients
        for prioritizer in self.prioritizers.values():
            clean_features = {}
            results_dict = getattr(prioritizer, results_key)
            for patient in all_patients:
                clean_features[patient] = results_dict[patient]
            setattr(prioritizer, results_key, clean_features)

    # labels
    ##################

    def load_patient_labels(self, patient_labels):
        for patient_label in patient_labels:
            patient = patient_label[0]
            candidateID = patient_label[1]
            if not self.label.get(patient):
                self.label[patient] = [candidateID]
            else:
                self.label[patient].append(candidateID)

    # Split and preparing corpus
    ######################

    def get_all_patients(self, type="gene"):
        merged_key = "feature_gene" if type == "gene" else "feature_variant"
        all_patients = list(getattr(self, merged_key).keys())
        return all_patients

    def split_patients(self, type="gene", test_size=0.3, random_state=42):
        from sklearn.model_selection import train_test_split
        all_patients = self.get_all_patients(type)
        self.train_patients, self.test_patients = train_test_split(
            all_patients, test_size=1, random_state=random_state
        )

    # Training 
    ######################

    def prepare_training_data(self, type="gene", label_col_substring="score"):
        merged_key = "feature_gene" if type == "gene" else "feature_variant"
        merged_results = getattr(self, merged_key)

        train_dfs = [merged_results[p] for p in self.train_patients if not merged_results[p].empty]
        df = pd.concat(train_dfs, keys=self.train_patients, names=["patient_id"])
        df = df.reset_index()

        # identifier by type
        id_col = "gene_symbol" if type == "gene" else "varId"

        # numerical features
        #feature_cols = df.select_dtypes(include=[np.number]).columns.tolist()
        #feature_cols = [col for col in feature_cols if label_col_substring not in col]
        feature_cols = df.iloc[:, self.quant_features_idx.values()[0]]#.select_dtypes(include=[np.number]).columns.tolist()
        #feature_cols = [col for col in feature_cols if label_col_substring not in col]
        self.feature_columns = feature_cols[1:] # TODo check this

        X = df[self.feature_columns]

        # Obtain labels
        y = []
        for row in zip(df["patient_id"], df[id_col]):
            if row[1] in self.label[row[0]]:
                y.append(1)
            else:
                y.append(0)

        groups = df.groupby("patient_id").size().to_numpy()
        return X, y, groups

    def train_model(self, type="gene"):
        X, y, groups = self.prepare_training_data(type="gene")
        self.model.train(X,y, groups)

    # Prediction
    ######################

    ## Predict the test set
    def predict_test(self, type="gene"):
        merged_key = "feature_gene" if type == "gene" else "feature_variant"
        id_col = "gene_symbol" if type == "gene" else "varId"
        merged_results = getattr(self, merged_key)
        predict_results = getattr(self, f"patient2{type}_results")

        if len(self.test_patients) == 0:
            self.test_patients = list(merged_results.keys())

        for patient in self.test_patients:
            df = merged_results[patient]
            if not self.feature_columns:
                feature_cols = df.select_dtypes(include=[np.number]).columns.tolist()
                feature_cols = [col for col in feature_cols if "score" not in col]
                self.feature_columns = feature_cols #[1:] # TODo check this Aqui esta pasando algo incoherente con respecto al training
            X_test = df[self.feature_columns]
            scores = self.model.predict(X_test)

            df = df.copy()
            df["score"] = scores
            df = df.sort_values("score", ascending=False)
            # adding ranking pos
            ranking = get_rank_metrics(df["score"].tolist(), df[id_col].tolist())
            print(f"Ranking for patient {patient}: {ranking[0:10]}")

            ranking = {row[0]:row[3] for row in ranking}
            df["rank"] = [ranking[candidate] for candidate in df[id_col]]
            cols = ["rank", "score"] + [col for col in df.columns if col not in ["rank", "score"]]
            predict_results[patient] = df[cols]
            self.quant_features_idx[patient] = [val + 2 for val in self.feature_quant_idx[patient]]
            self.qual_features_idx[patient] = [val + 2 for val in self.feature_qual_idx[patient]]

    
    def get_combined_results(self, type="gene"):
        common_results = getattr(self, f"patient2{type}_results")
        for i, df in enumerate(common_results.values()):
            # add a column with the key
            df["pat_number"] = i

        # Concatenate only common columns
        combined_df = pd.concat([df for df in common_results.values()], ignore_index=True)
        quant_idx = next(iter(self.quant_features_idx.values()))
        qual_idx = next(iter(self.qual_features_idx.values()))
        return combined_df, quant_idx, qual_idx


import numpy as np
import pandas as pd


class HeuristicModelRRF_with_consensus_penalty:
    """
    Reciprocal Rank Fusion (RRF) with proportional
    consensus weighting.

    Higher scores indicate better-ranked variants.
    """

    def __init__(self, k=60, top_n=50):
        self.k = k
        self.top_n = top_n

    def train(self, X, y=None, groups=None):
        pass

    def predict(self, X):
        rank_cols = [
            col for col in X.columns
            if col.startswith("rank_")
        ]

        if not rank_cols:
            raise ValueError("No ranking columns found")

        df_ranks = X[rank_cols].apply(
            pd.to_numeric, errors="coerce"
        )

        # Only ranks within the top N count as support
        df_ranks = df_ranks.where(
            (df_ranks > 0) & (df_ranks <= self.top_n)
        )

        # Calculate RRF score
        rrf_scores = (
            1 / (self.k + df_ranks)
        ).fillna(0).sum(axis=1)

        # Proportion of prioritizers supporting each variant
        support = df_ranks.notna().sum(axis=1)
        support_ratio = support / len(rank_cols)

        # Apply proportional consensus penalty
        rrf_scores = rrf_scores * support_ratio

        return rrf_scores.to_numpy()



class HeuristicModelRRF:
    """
    A heuristic model that combines rankings using
    Reciprocal Rank Fusion (RRF).

    Higher scores indicate better-ranked variants.
    """

    def __init__(self, k=60):
        self.k = k

    def train(self, X, y=None, groups=None):
        pass  # no training needed

    def predict(self, X):
        rank_cols = [col for col in X.columns if col.startswith("rank_")]
        df_ranks = X[rank_cols].apply(pd.to_numeric, errors="coerce")

        # Invalid ranks are treated as missing
        df_ranks = df_ranks.where(df_ranks > 0)

        # Calculate RRF score for each variant
        rrf_scores = (1 / (self.k + df_ranks)).fillna(0).sum(axis=1)

        return rrf_scores.to_numpy()

class HeuristicModelSimpleMean:

    def train(self, X, y=None, groups=None):
        pass

    def predict(self, X):
        rank_cols = [col for col in X.columns if col.startswith("rank_")]
        df_ranks = X[rank_cols].apply(pd.to_numeric, errors='coerce')
        return -1 * df_ranks.mean(axis=1, skipna=True).to_numpy()

class HeuristicModelMeanWithPresence:

    def train(self, X, y=None, groups=None):
        pass 

    def predict(self, X):
        rank_cols = [col for col in X.columns if col.startswith("rank_")]
        df_ranks = X[rank_cols].apply(pd.to_numeric, errors='coerce')
        
        worst_rank = df_ranks.max().max()
        penalty_value = worst_rank + 1
        df_filled = df_ranks.fillna(penalty_value)
        mean_ranks = df_filled.mean(axis=1)
        return -1 * mean_ranks.to_numpy()

class HeuristicModel():
    """
    A heuristic model that ranks items based on the minimum rank
    """

    def train(self, X, y=None, groups=None):
        pass  # no training needed

    def predict(self, X):
        rank_cols = [col for col in X.columns if col.startswith("rank_")]
        X[rank_cols] = X[rank_cols].apply(pd.to_numeric, errors='coerce')
        return -1 * X[rank_cols].min(axis=1, skipna=True).to_numpy()

class XGBoostRankerModel:

    def __init__(self, **params):
        default_params = {
            "objective": "rank:pairwise", 
            "learning_rate": 0.1,
            "n_estimators": 100,
            "max_depth": 6,
            "random_state": 42
        }
        default_params.update(params)
        self.model = XGBRanker(**default_params)

    def train(self, X, y, group):
        self.model.fit(X, y, group=group)

    def predict(self, X):
        return self.model.predict(X) #Predicted scores (higher means more relevant)

class LogisticRegressionModel:

    def __init__(self, **params):
        from sklearn.linear_model import LogisticRegression
        default_params = {}
        default_params.update(params)
        self.model = LogisticRegression()

    def train(self, X, y, group):
        self.model.fit(X, y)

    def predict(self,X):
        return self.model.predict_proba(X)[:,1]