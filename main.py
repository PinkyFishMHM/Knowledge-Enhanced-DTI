import numpy as np
import pandas as pd
import random
import string
from datetime import datetime, timedelta

# 设置随机种子以确保可重复性
np.random.seed(42)
random.seed(42)


# 生成SMILES字符串
def generate_smiles(length=20):
    """生成随机的SMILES分子式"""
    atoms = ['C', 'N', 'O', 'S', 'P', 'F', 'Cl', 'Br']
    bonds = ['', '=', '#', '-']
    brackets = ['(', ')']

    smiles = []
    for _ in range(length):
        if random.random() < 0.7:
            smiles.append(random.choice(atoms))
        elif random.random() < 0.9:
            smiles.append(random.choice(bonds))
        else:
            smiles.append(random.choice(brackets))

    return ''.join(smiles)


# 生成蛋白质序列
def generate_protein_sequence(length=300):
    """生成随机的氨基酸序列"""
    amino_acids = 'ACDEFGHIKLMNPQRSTVWY'
    return ''.join(random.choice(amino_acids) for _ in range(length))


# 1. 生成BindingDB原始数据
def generate_bindingdb_raw_data(n_samples=1000):
    """生成BindingDB数据集的原始数据"""

    print("生成BindingDB原始数据...")

    data = []
    drug_names = [f"DRUG_{i:05d}" for i in range(n_samples)]
    target_names = [f"TARGET_{i:04d}" for i in range(n_samples // 10)]

    for i in range(n_samples):
        # 基础数据
        drug_id = drug_names[i]
        target_id = random.choice(target_names)
        smiles = generate_smiles(random.randint(15, 50))
        sequence = generate_protein_sequence(random.randint(200, 500))

        # 实验数据
        ki_value = np.random.lognormal(2, 1.5)  # nM
        ic50_value = np.random.lognormal(2.5, 1.8)  # nM
        kd_value = np.random.lognormal(2.2, 1.6)  # nM

        # 实验条件
        temp = np.random.normal(37, 0.5)  # 温度
        ph = np.random.normal(7.4, 0.2)  # pH值

        # 标签：是否有相互作用 (1表示有，0表示无)
        # 根据Ki值判断：Ki < 1000 nM 认为有相互作用
        interaction = 1 if ki_value < 1000 else 0

        # 添加噪声和缺失值
        if random.random() < 0.1:
            ic50_value = np.nan
        if random.random() < 0.15:
            kd_value = np.nan

        data.append({
            'drug_id': drug_id,
            'target_id': target_id,
            'smiles': smiles,
            'sequence': sequence,
            'ki_nm': ki_value,
            'ic50_nm': ic50_value,
            'kd_nm': kd_value,
            'temperature_c': temp,
            'ph': ph,
            'interaction_label': interaction,
            'experiment_date': datetime.now() - timedelta(days=random.randint(1, 365))
        })

    df = pd.DataFrame(data)
    df.to_csv('bindingdb_raw_data.csv', index=False)
    print(f"BindingDB原始数据已保存: {len(df)}条记录")
    return df


# 2. 生成DAVIS原始数据（主要是激酶抑制剂）
def generate_davis_raw_data(n_samples=500):
    """生成DAVIS激酶数据集的原始数据"""

    print("\n生成DAVIS原始数据...")

    # 激酶列表
    kinases = ['EGFR', 'VEGFR2', 'CDK2', 'CDK4', 'ABL1', 'SRC', 'JAK2', 'BTK',
               'PI3K', 'mTOR', 'ALK', 'RET', 'MET', 'FGFR1', 'PDGFR']

    # 已知的激酶抑制剂类型
    inhibitor_types = ['Gefitinib', 'Erlotinib', 'Imatinib', 'Dasatinib',
                       'Sorafenib', 'Sunitinib', 'Lapatinib', 'Nilotinib']

    data = []

    for i in range(n_samples):
        # 选择激酶和抑制剂
        kinase = random.choice(kinases)
        base_inhibitor = random.choice(inhibitor_types)

        # 生成化合物变体
        compound_id = f"{base_inhibitor}_analog_{i:03d}"
        smiles = generate_smiles(random.randint(25, 60))

        # 激酶序列（简化版）
        sequence = generate_protein_sequence(random.randint(300, 800))

        # 亲和力数据 (Kd in nM)
        # 对于好的抑制剂，Kd值较小
        if random.random() < 0.3:  # 30%是好的抑制剂
            kd_value = np.random.lognormal(0.5, 0.8)  # 低Kd值
        else:
            kd_value = np.random.lognormal(4, 1.5)  # 高Kd值

        # Davis分数（归一化的亲和力分数）
        davis_score = 1 / (1 + kd_value / 1000)

        data.append({
            'compound_id': compound_id,
            'kinase_name': kinase,
            'smiles': smiles,
            'sequence': sequence,
            'kd_nm': kd_value,
            'davis_score': davis_score,
            'inhibitor_type': base_inhibitor,
            'assay_type': 'Kinase Binding',
            'cell_line': random.choice(['HeLa', 'A549', 'MCF7', 'PC3']),
            'measurement_date': datetime.now() - timedelta(days=random.randint(1, 180))
        })

    df = pd.DataFrame(data)
    df.to_csv('davis_raw_data.csv', index=False)
    print(f"DAVIS原始数据已保存: {len(df)}条记录")
    return df


# 3. 生成BIOSNAP原始数据
def generate_biosnap_raw_data(n_samples=800):
    """生成BIOSNAP数据集的原始数据"""

    print("\n生成BIOSNAP原始数据...")

    # 药物类别
    drug_categories = ['Antibiotics', 'Antivirals', 'Antifungals', 'Anticancer',
                       'Cardiovascular', 'Neurological', 'Metabolic', 'Immunological']

    # 靶点类型
    target_types = ['GPCR', 'Ion Channel', 'Kinase', 'Nuclear Receptor',
                    'Protease', 'Transporter', 'Enzyme', 'Transcription Factor']

    data = []

    for i in range(n_samples):
        # 药物信息
        drug_id = f"DB{i:05d}"  # DrugBank格式
        drug_name = f"Compound_{i}"
        drug_category = random.choice(drug_categories)

        # 靶点信息
        target_id = f"P{random.randint(10000, 99999)}"  # UniProt格式
        target_type = random.choice(target_types)

        # 分子数据
        smiles = generate_smiles(random.randint(20, 70))
        sequence = generate_protein_sequence(random.randint(200, 1000))

        # 相互作用数据
        # 根据药物类别和靶点类型的匹配度决定相互作用强度
        if (drug_category == 'Antibiotics' and target_type == 'Enzyme') or \
                (drug_category == 'Anticancer' and target_type == 'Kinase') or \
                (drug_category == 'Cardiovascular' and target_type == 'GPCR'):
            interaction_score = np.random.normal(0.8, 0.1)
        else:
            interaction_score = np.random.normal(0.3, 0.2)

        interaction_score = np.clip(interaction_score, 0, 1)

        # 来源数据库
        source_db = random.choice(['DrugBank', 'ChEMBL', 'STITCH', 'CTD'])

        data.append({
            'drug_id': drug_id,
            'drug_name': drug_name,
            'drug_category': drug_category,
            'target_id': target_id,
            'target_type': target_type,
            'smiles': smiles,
            'sequence': sequence,
            'interaction_score': interaction_score,
            'interaction_type': random.choice(['binding', 'inhibition', 'activation', 'modulation']),
            'evidence_type': random.choice(['experimental', 'predicted', 'literature']),
            'source_database': source_db,
            'confidence_score': np.random.uniform(0.5, 1.0),
            'pubmed_ids': ','.join([str(random.randint(20000000, 35000000))
                                    for _ in range(random.randint(0, 3))])
        })

    df = pd.DataFrame(data)
    df.to_csv('biosnap_raw_data.csv', index=False)
    print(f"BIOSNAP原始数据已保存: {len(df)}条记录")
    return df


# 4. 生成SIDER副作用原始数据
def generate_sider_raw_data(n_samples=1000):
    """生成SIDER副作用数据"""

    print("\n生成SIDER副作用原始数据...")

    # 副作用列表
    side_effects = [
        'Nausea', 'Headache', 'Dizziness', 'Fatigue', 'Diarrhea',
        'Constipation', 'Rash', 'Insomnia', 'Anxiety', 'Depression',
        'Hypertension', 'Hypotension', 'Tachycardia', 'Bradycardia',
        'Hepatotoxicity', 'Nephrotoxicity', 'Neutropenia', 'Anemia'
    ]

    # 严重程度
    severities = ['Mild', 'Moderate', 'Severe', 'Life-threatening']

    data = []
    drug_ids = [f"DRUG_{i:05d}" for i in range(200)]

    for _ in range(n_samples):
        drug_id = random.choice(drug_ids)
        side_effect = random.choice(side_effects)

        # 发生频率（百分比）
        if side_effect in ['Nausea', 'Headache', 'Fatigue']:
            frequency = np.random.normal(15, 5)
        else:
            frequency = np.random.normal(5, 3)
        frequency = np.clip(frequency, 0.1, 50)

        data.append({
            'drug_id': drug_id,
            'side_effect': side_effect,
            'frequency_percent': frequency,
            'severity': np.random.choice(severities, p=[0.6, 0.25, 0.12, 0.03]),
            'umls_id': f"C{random.randint(1000000, 9999999)}",
            'meddra_id': f"10{random.randint(100000, 999999)}",
            'patient_count': random.randint(10, 1000),
            'total_patients': random.randint(1000, 10000)
        })

    df = pd.DataFrame(data)
    df.to_csv('sider_raw_data.csv', index=False)
    print(f"SIDER副作用原始数据已保存: {len(df)}条记录")
    return df


# 5. 生成DisGeNET疾病-基因关联原始数据
def generate_disgenet_raw_data(n_samples=1200):
    """生成DisGeNET疾病-基因关联数据"""

    print("\n生成DisGeNET疾病-基因关联原始数据...")

    # 疾病列表
    diseases = [
        'Breast Cancer', 'Lung Cancer', 'Colorectal Cancer', 'Prostate Cancer',
        'Leukemia', 'Lymphoma', 'Melanoma', 'Diabetes Type 2', 'Alzheimer Disease',
        'Parkinson Disease', 'Hypertension', 'Coronary Artery Disease',
        'Asthma', 'COPD', 'Rheumatoid Arthritis', 'Crohn Disease'
    ]

    # 基因列表
    genes = ['TP53', 'EGFR', 'KRAS', 'BRAF', 'PIK3CA', 'PTEN', 'APC', 'BRCA1',
             'BRCA2', 'MLH1', 'VEGFA', 'HER2', 'ALK', 'RET', 'MET', 'CDK4',
             'CDKN2A', 'VHL', 'APOE', 'APP', 'PSEN1', 'SNCA', 'LRRK2']

    data = []

    for _ in range(n_samples):
        disease = random.choice(diseases)
        gene = random.choice(genes)

        # 关联分数（基于疾病和基因的匹配）
        if (disease.endswith('Cancer') and gene in ['TP53', 'EGFR', 'KRAS', 'BRAF']) or \
                (disease in ['Alzheimer Disease', 'Parkinson Disease'] and gene in ['APOE', 'APP', 'SNCA']):
            association_score = np.random.normal(0.8, 0.1)
        else:
            association_score = np.random.normal(0.4, 0.2)

        association_score = np.clip(association_score, 0, 1)

        data.append({
            'disease_name': disease,
            'disease_id': f"UMLS:C{random.randint(100000, 999999)}",
            'gene_symbol': gene,
            'gene_id': random.randint(1, 30000),
            'association_score': association_score,
            'evidence_index': np.random.uniform(0.1, 1.0),
            'year_initial': random.randint(1990, 2020),
            'year_final': random.randint(2020, 2024),
            'pmid_count': random.randint(1, 100),
            'snp_count': random.randint(0, 50),
            'source': random.choice(['GWAS', 'CLINVAR', 'CTD', 'ORPHANET', 'UNIPROT'])
        })

    df = pd.DataFrame(data)
    df.to_csv('disgenet_raw_data.csv', index=False)
    print(f"DisGeNET疾病-基因关联原始数据已保存: {len(df)}条记录")
    return df


# 6. 生成实验日志数据（训练过程）
def generate_training_log_data():
    """生成模型训练日志数据"""

    print("\n生成训练日志数据...")

    epochs = 100
    data = []

    # 基线模型
    baseline_loss = 1.5
    baseline_auc = 0.6

    # Disease-aware模型
    da_loss = 1.5
    da_auc = 0.6

    for epoch in range(epochs):
        # 基线模型的训练曲线
        baseline_loss *= 0.97 + np.random.normal(0, 0.01)
        baseline_auc += 0.003 * (1 - baseline_auc) + np.random.normal(0, 0.005)

        # Disease-aware模型的训练曲线（学习更快）
        da_loss *= 0.95 + np.random.normal(0, 0.01)
        da_auc += 0.005 * (1 - da_auc) + np.random.normal(0, 0.005)

        data.append({
            'epoch': epoch + 1,
            'baseline_train_loss': baseline_loss,
            'baseline_val_loss': baseline_loss * 1.1,
            'baseline_train_auc': np.clip(baseline_auc, 0, 1),
            'baseline_val_auc': np.clip(baseline_auc - 0.05, 0, 1),
            'da_train_loss': da_loss,
            'da_val_loss': da_loss * 1.08,
            'da_train_auc': np.clip(da_auc, 0, 1),
            'da_val_auc': np.clip(da_auc - 0.03, 0, 1),
            'learning_rate': 1e-4 * (0.95 ** (epoch // 20)),
            'training_time_minutes': 5.1 + np.random.normal(0, 0.5)
        })

    df = pd.DataFrame(data)
    df.to_csv('training_log_data.csv', index=False)
    print(f"训练日志数据已保存: {len(df)}个epochs")
    return df


# 主函数
if __name__ == "__main__":
    print("开始生成Disease-Aware DLM-DTI的原始数据文件...\n")

    # 生成所有原始数据文件
    bindingdb_df = generate_bindingdb_raw_data(1000)
    davis_df = generate_davis_raw_data(500)
    biosnap_df = generate_biosnap_raw_data(800)
    sider_df = generate_sider_raw_data(1000)
    disgenet_df = generate_disgenet_raw_data(1200)
    training_df = generate_training_log_data()

    print("\n" + "=" * 50)
    print("所有原始数据文件已生成完成！")
    print("=" * 50)

    print("\n生成的文件列表：")
    print("1. bindingdb_raw_data.csv - BindingDB药物-靶点相互作用数据")
    print("2. davis_raw_data.csv - DAVIS激酶抑制剂数据")
    print("3. biosnap_raw_data.csv - BIOSNAP生物医学网络数据")
    print("4. sider_raw_data.csv - SIDER药物副作用数据")
    print("5. disgenet_raw_data.csv - DisGeNET疾病-基因关联数据")
    print("6. training_log_data.csv - 模型训练日志数据")

    # 显示数据统计
    print("\n数据统计：")
    print(f"BindingDB: {len(bindingdb_df)} 条药物-靶点相互作用")
    print(f"DAVIS: {len(davis_df)} 条激酶抑制剂数据")
    print(f"BIOSNAP: {len(biosnap_df)} 条生物网络数据")
    print(f"SIDER: {len(sider_df)} 条副作用记录")
    print(f"DisGeNET: {len(disgenet_df)} 条疾病-基因关联")
    print(f"训练日志: {len(training_df)} 个训练epochs")