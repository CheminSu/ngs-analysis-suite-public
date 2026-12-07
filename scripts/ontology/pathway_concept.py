"""Pathway disease concept ('-opathy') classification + actionability.

Maps a gene to one or more *clinical pathway concepts* — the level above
Reactome that clinicians actually reason in (mTORopathy, RASopathy,
mitochondriopathy, channelopathy, ...).

Two-level ontology
------------------
Every '-opathy' concept belongs to exactly one **system axis** (病態軸) —
the answer to "which cellular system is broken?". This is the framing the
user reasons in: not "which organ" but "which cell machine fails, and how
do symptoms then fall out of that". The seven axes are:

  developmental_signaling   発生シグナル系     成長・分化を決めるシグナル
  cilia_cytoskeleton        細胞のアンテナ・骨格系  一次線毛・中心体・微小管
  gene_expression           遺伝子発現装置系    クロマチン〜スプライシング〜翻訳
  connective_ecm            結合組織・細胞外基質系  コラーゲン・糖鎖・支持組織
  excitability_contraction  興奮性・収縮系     チャネル・サルコメア・膜骨格
  organelle_metabolism      細胞小器官・代謝系   ミトコンドリア〜リソソーム〜分解
  immune_inflammation       免疫・炎症系      IFN・インフラマソーム・補体・JAK-STAT

For each concept we record:

  system         — which system axis (病態軸) this concept belongs to
  pathway        — biological pathway name
  state          — typical molecular state when affected (gain / loss / accumulation)
  concept        — clinical disease concept ('-opathy')
  genes          — curated core gene set
  actionability  — known targeted therapy or surveillance, plus evidence level
  evidence       — strong / emerging / limited / supportive_only

Gene lists are curated baselines drawn from review literature (see source
notes per concept). They are deliberately small — only the *core* genes
that unambiguously belong. Edge cases stay unclassified so a downstream
reviewer is forced to look, instead of being misled by a confident-but-
wrong assignment. Genes that legitimately span two systems (e.g. POLG =
mitochondrial maintenance + DNA repair) are pipe-joined across both — that
double membership is biologically real, not noise.
"""
from __future__ import annotations

# ════════════════════════════════════════════════════════════════════════
# System axes (病態軸) — "which cellular system is broken?".
#   label : human-readable axis name (日本語 + english machine key)
#   desc  : one-paragraph explanation — what machine fails AND how symptoms
#           then present. This text is what populates the new
#           `Pathway_System_Desc` / `cellular_system_broken` report column.
# ════════════════════════════════════════════════════════════════════════
SYSTEM_AXES = {
    'developmental_signaling': {
        'label': '発生シグナル系 (developmental signaling)',
        'desc': '細胞の増殖・分化・生存を決める発生シグナル（RAS-MAPK / PI3K-AKT-mTOR / シナプス形成）が壊れる軸。'
                'シグナルの過剰活性化で、成長障害・特徴的顔貌・心奇形・皮質形成異常・難治てんかん・腫瘍素因として表れる。',
    },
    'cilia_cytoskeleton': {
        'label': '細胞のアンテナ・骨格系 (cilia / centrosome / microtubule)',
        'desc': '細胞のアンテナ（一次線毛・運動線毛）と分裂・移動の足場（中心体・微小管/チューブリン）が壊れる軸。'
                '腎嚢胞・網膜変性・多指・脳奇形（滑脳症/小脳低形成）・小頭症・骨格異常として表れる。',
    },
    'gene_expression': {
        'label': '遺伝子発現装置系 (chromatin / splicing / ribosome / nuclear traffic)',
        'desc': '遺伝子をいつ・どれだけ・どう読むかを担う装置（クロマチン修飾・コヒーシン/コンデンシン・スプライソソーム・'
                'リボソーム/翻訳・核膜孔輸送・テロメア維持）が壊れる軸。発達遅滞・知的障害・特徴的顔貌・多発奇形・'
                '骨髄不全・発癌素因として表れる。',
    },
    'connective_ecm': {
        'label': '結合組織・細胞外基質系 (collagen / fibrillin / ECM / glycosylation)',
        'desc': '体を支える結合組織と細胞外基質（コラーゲン・フィブリリン・エラスチン・プロテオグリカン糖鎖・'
                'タンパク糖鎖修飾）が壊れる軸。関節過可動または拘縮・側弯・骨脆弱性/骨系統異常・皮膚や血管の脆弱性・'
                '低身長・多臓器の糖鎖異常として表れる。',
    },
    'excitability_contraction': {
        'label': '興奮性・収縮系 (ion channel / sarcomere / cytoskeleton / membrane)',
        'desc': '膜の電気的興奮性と筋収縮・細胞接着の装置（イオンチャネル・サルコメア・アクチン/ミオシン・'
                'ジストロフィン-糖タンパク複合体・核ラミナ・デスモソーム）が壊れる軸。ミオトニア・周期性四肢麻痺・'
                '筋力低下・心筋症・不整脈・関節拘縮として表れる。',
    },
    'organelle_metabolism': {
        'label': '細胞小器官・代謝・分解系 (mitochondria / peroxisome / lysosome / Golgi / degradation)',
        'desc': '細胞小器官とそのエネルギー代謝・物質処理・分解再利用（ミトコンドリア呼吸鎖・ペルオキシソーム・'
                'リソソーム蓄積・ゴルジ体輸送・プロテアソーム/オートファジー）が壊れる軸。'
                '高エネルギー臓器を中心とした多臓器障害・神経退行・肝障害・筋症状・蓄積症・自己炎症として表れる。',
    },
    'immune_inflammation': {
        'label': '免疫・炎症系 (interferon / inflammasome / complement / JAK-STAT)',
        'desc': '自然免疫の感知と炎症シグナル（I型インターフェロン・インフラマソーム・補体・免疫細胞アクチン・'
                'JAK-STAT）が壊れる軸。過剰活性化で、発熱・皮疹・凍瘡様病変・血管炎・自己炎症・血栓性微小血管症・'
                '免疫不全として表れる。',
    },
    'small_molecule_metabolism': {
        'label': '小分子代謝系 (intermediary metabolism / IEM)',
        'desc': '可溶性酵素による中間代謝（アミノ酸・有機酸・尿素回路・脂肪酸酸化・糖質・補酵素/ビタミン・金属）が'
                '壊れる軸＝先天代謝異常症。代謝産物の蓄積か欠乏で、哺乳不良・嘔吐・代謝性アシドーシス・高アンモニア血症・'
                '低血糖・退行・急性代謝クリーゼとして表れる（多くは食事・補充療法に反応）。',
    },
    'membrane_transport': {
        'label': '膜輸送系 (solute carriers / ABC transporters / pumps)',
        'desc': '細胞膜を介した物質の出し入れ（SLCトランスポーター・ABCトランスポーター・イオンポンプ）が壊れる軸。'
                '基質の輸送不全で、腎尿細管異常（電解質・アミノ酸・糖の喪失）・胆汁うっ滞・嚢胞性線維症様病態・'
                '網膜変性・神経症状として表れる。',
    },
    'adaptive_immunity': {
        'label': '適応免疫系 (T/B cell / immunoglobulin / antigen presentation)',
        'desc': '獲得免疫の細胞と分子（T細胞・B細胞の発生と受容体・免疫グロブリン・抗原提示）が壊れる軸＝原発性免疫不全。'
                '反復・重症・日和見感染、ワクチン関連感染、自己免疫、リンパ増殖として表れる（HSCT/遺伝子治療の対象が多い）。',
    },
    'hematopoietic_coagulation': {
        'label': '血液・凝固系 (hemoglobin / red cell / platelet / coagulation)',
        'desc': '赤血球（ヘモグロビン・膜・酵素）・血小板・凝固因子が壊れる軸。溶血性貧血・小球性貧血・出血傾向'
                '（関節内出血・粘膜出血）・血栓傾向として表れる。',
    },
    'endocrine_hormonal': {
        'label': '内分泌・ホルモン系 (hormone synthesis / receptor / sex development)',
        'desc': 'ホルモンの合成・受容・性分化を担う分子（ステロイド合成酵素・甲状腺ホルモン合成・性分化遺伝子・'
                '膵β細胞）が壊れる軸。性分化異常・先天性副腎過形成・甲状腺機能低下・若年糖尿病・成長/思春期異常として表れる。',
    },
    'proteostasis_aggregation': {
        'label': 'タンパク質恒常性・蓄積系 (proteinopathy / aggregation)',
        'desc': '特定タンパクの異常な凝集・蓄積（タウ・αシヌクレイン・TDP-43/FUS・ポリグルタミン・プリオン）で'
                '神経細胞が壊れる軸。多くは成人発症の神経変性として、認知症・パーキンソニズム・運動ニューロン病・'
                '失調・舞踏運動として表れる。',
    },
}


# ════════════════════════════════════════════════════════════════════════
# System axis → therapeutic modality class (治療入口).
#   modalities : controlled vocabulary of the modality CLASSES that typically
#                open the door for this axis. Lets the patient's leading
#                病態軸 auto-suggest a treatment bucket → feeds the 8-step
#                modality-assignment stage instead of a free-text blob.
#   note       : one-line Japanese summary.
# Vocabulary: diet/substrate, cofactor/vitamin, ERT, substrate_reduction,
#   chelation, small_molecule, ASO, siRNA, gene_therapy, mRNA/LNP,
#   factor_replacement, hormone_replacement, biologic, JAK_inhibitor,
#   complement_inhibitor, HSCT, organ_transplant, device, surveillance,
#   supportive.
# ════════════════════════════════════════════════════════════════════════
SYSTEM_MODALITIES = {
    'developmental_signaling':  {'modalities': ['small_molecule', 'surveillance'],
                                 'note': '経路阻害薬 (mTOR/MEK 阻害) + 腫瘍サーベイランス'},
    'cilia_cytoskeleton':       {'modalities': ['small_molecule', 'surveillance', 'supportive'],
                                 'note': 'tolvaptan(ADPKD) 等。多くは臓器サーベイランスと支持療法'},
    'gene_expression':          {'modalities': ['ASO', 'HSCT', 'supportive'],
                                 'note': 'ASO(一部) / 骨髄不全には HSCT / 多くは支持療法'},
    'connective_ecm':           {'modalities': ['small_molecule', 'surveillance', 'supportive'],
                                 'note': 'losartan/βブロッカー(大動脈) + 骨格・眼サーベイランス'},
    'excitability_contraction': {'modalities': ['small_molecule', 'ASO', 'gene_therapy', 'device'],
                                 'note': 'チャネル薬 / DMD は exon-skipping ASO・遺伝子治療 / ICD'},
    'organelle_metabolism':     {'modalities': ['ERT', 'substrate_reduction', 'cofactor/vitamin', 'HSCT', 'gene_therapy'],
                                 'note': 'リソソーム病=ERT/基質減量, ミト=補酵素, 一部 HSCT/遺伝子治療'},
    'small_molecule_metabolism':{'modalities': ['diet/substrate', 'cofactor/vitamin', 'chelation', 'organ_transplant'],
                                 'note': '食事制限・基質補充・補酵素が第一選択。Wilson=キレート, 一部移植'},
    'membrane_transport':       {'modalities': ['small_molecule', 'diet/substrate', 'supportive'],
                                 'note': 'CFTR modulator / GLUT1 はケトン食 / 電解質管理'},
    'immune_inflammation':      {'modalities': ['biologic', 'JAK_inhibitor', 'complement_inhibitor'],
                                 'note': 'IL-1阻害(CAPS) / JAK阻害(IFN病) / 補体阻害(aHUS)'},
    'adaptive_immunity':        {'modalities': ['HSCT', 'gene_therapy', 'biologic', 'small_molecule'],
                                 'note': 'SCID は HSCT/遺伝子治療が根治. Ig補充・感染予防'},
    'hematopoietic_coagulation':{'modalities': ['factor_replacement', 'gene_therapy', 'small_molecule', 'HSCT'],
                                 'note': '血友病=因子補充/遺伝子治療, SCD/βサラセミア=遺伝子編集/HSCT'},
    'endocrine_hormonal':       {'modalities': ['hormone_replacement', 'small_molecule', 'surveillance'],
                                 'note': 'ホルモン補充(甲状腺/副腎) / MODYはSU薬で genotype直結治療'},
    'proteostasis_aggregation': {'modalities': ['ASO', 'supportive'],
                                 'note': 'HTT/SOD1/PRNP-lowering ASO(治験) / 多くは支持療法'},
}


# ════════════════════════════════════════════════════════════════════════
# System axis → expected ORGAN signature (病態軸が典型的に侵す臓器).
# Organ labels MUST match ontology/organ_axis.ORGAN_AXES keys. Used by the
# system_match score: how much of the patient's observed organ involvement
# is explained by a candidate gene's mechanism.
# ════════════════════════════════════════════════════════════════════════
SYSTEM_ORGAN_SIGNATURE = {
    'developmental_signaling':  {'神経 (neuro)', '頭蓋顔面 (craniofacial)', '心血管 (cardiovascular)', '皮膚 (dermatologic)', '骨格 (skeletal)'},
    'cilia_cytoskeleton':       {'腎・泌尿 (renal/GU)', '眼 (ocular)', '神経 (neuro)', '骨格 (skeletal)', '肝消化 (hepatic/GI)'},
    'gene_expression':          {'神経 (neuro)', '頭蓋顔面 (craniofacial)', '骨格 (skeletal)', '血液 (hematologic)'},
    'connective_ecm':           {'骨格 (skeletal)', '眼 (ocular)', '心血管 (cardiovascular)', '皮膚 (dermatologic)', '聴覚 (auditory)'},
    'excitability_contraction': {'筋 (muscular)', '心血管 (cardiovascular)', '神経 (neuro)'},
    'organelle_metabolism':     {'神経 (neuro)', '筋 (muscular)', '肝消化 (hepatic/GI)', '心血管 (cardiovascular)', '内分泌・代謝 (endocrine/metabolic)', '眼 (ocular)'},
    'small_molecule_metabolism':{'神経 (neuro)', '肝消化 (hepatic/GI)', '内分泌・代謝 (endocrine/metabolic)', '筋 (muscular)'},
    'membrane_transport':       {'腎・泌尿 (renal/GU)', '神経 (neuro)', '肝消化 (hepatic/GI)', '眼 (ocular)'},
    'immune_inflammation':      {'免疫 (immune)', '皮膚 (dermatologic)', '神経 (neuro)', '血液 (hematologic)', '骨格 (skeletal)'},
    'adaptive_immunity':        {'免疫 (immune)', '血液 (hematologic)', '肝消化 (hepatic/GI)'},
    'hematopoietic_coagulation':{'血液 (hematologic)', '心血管 (cardiovascular)'},
    'endocrine_hormonal':       {'内分泌・代謝 (endocrine/metabolic)', '骨格 (skeletal)'},
    'proteostasis_aggregation': {'神経 (neuro)'},
}

# label → axis key (labels are unique) for reverse lookups by consumers.
SYSTEM_KEY_BY_LABEL = {ax['label']: key for key, ax in SYSTEM_AXES.items()}


# Each concept entry maps the clinical pathway concept to its system axis,
# core genes, and actionability. Adding new concepts: keep gene lists tight,
# prefer leaving a gene out over forcing it into a borderline category, and
# always set 'system' to one of SYSTEM_AXES.
PATHWAY_CONCEPTS = {
    # ── 発生シグナル系 ────────────────────────────────────────────────────
    'mTORopathy': {
        'system': 'developmental_signaling',
        'pathway': 'mTOR signaling',
        'state': 'hyperactivation',
        # Source: focal cortical dysplasia / TSC review literature, OMIM
        # entries. Includes both upstream (PTEN, PIK3CA) and core (MTOR,
        # TSC1/2, RHEB) and GATOR1 complex (DEPDC5, NPRL2/3).
        'genes': {
            'MTOR', 'TSC1', 'TSC2', 'PTEN', 'PIK3CA', 'PIK3R2', 'AKT1', 'AKT2', 'AKT3',
            'DEPDC5', 'NPRL2', 'NPRL3', 'RHEB', 'STRADA', 'STK11',
        },
        'actionability': 'rapamycin / everolimus — established for TSC, off-label for focal cortical dysplasia / hemimegalencephaly. Vigabatrin first-line for TSC infantile spasms.',
        'evidence': 'strong',
    },
    'RASopathy': {
        'system': 'developmental_signaling',
        'pathway': 'RAS-MAPK signaling',
        'state': 'hyperactivation',
        # Noonan / Costello / CFC / cardiofaciocutaneous syndrome panel.
        'genes': {
            'PTPN11', 'KRAS', 'NRAS', 'HRAS', 'BRAF', 'RAF1', 'MAP2K1', 'MAP2K2',
            'SOS1', 'SOS2', 'SHOC2', 'CBL', 'RIT1', 'RRAS', 'RRAS2', 'A2ML1',
            'SPRED1', 'NF1', 'LZTR1', 'PPP1CB', 'MRAS', 'RASA2',
        },
        'actionability': 'MEK inhibitors (trametinib, cobimetinib) — emerging clinical use for severe RASopathy phenotypes; lymphatic anomalies in Noonan respond to MEK inhibition.',
        'evidence': 'emerging',
    },
    'synaptopathy': {
        'system': 'developmental_signaling',
        'pathway': 'synapse formation / neurotransmission',
        'state': 'synaptic dysfunction',
        # Core synaptic scaffold / vesicle-release / adhesion genes used as a
        # developmental synaptopathy group (DEE + ID + ASD). Ligand/voltage
        # channels themselves stay in channelopathy.
        'genes': {
            'STXBP1', 'SYNGAP1', 'SHANK1', 'SHANK2', 'SHANK3', 'NRXN1', 'NLGN1',
            'NLGN3', 'NLGN4X', 'DLG4', 'SYN1', 'SYT1', 'CASK', 'IQSEC2',
            'CNTNAP2', 'STX1B', 'SYNJ1', 'DNM1', 'AP2M1',
        },
        'actionability': 'largely supportive — seizure management tailored to the gene; no targeted disease-modifying therapy yet, though several (STXBP1, SYNGAP1) have active natural-history registries and trial pipelines.',
        'evidence': 'limited',
    },

    # ── 細胞のアンテナ・骨格系 ───────────────────────────────────────────
    'ciliopathy': {
        'system': 'cilia_cytoskeleton',
        'pathway': 'ciliary structure / function',
        'state': 'structural or functional disruption',
        # Bardet-Biedl, Joubert, Meckel-Gruber, NPHP, Alström, polycystic
        # kidney disease, primary ciliary dyskinesia.
        'genes': {
            'BBS1', 'BBS2', 'BBS4', 'BBS5', 'BBS7', 'BBS9', 'BBS10', 'BBS12',
            'ARL6', 'MKKS', 'MKS1', 'TTC8', 'TRIM32', 'CEP290', 'CEP19', 'IFT172',
            'WDPCP', 'IFT74', 'BBIP1',
            'ALMS1',
            'NPHP1', 'NPHP3', 'NPHP4', 'IQCB1', 'GLIS2', 'INVS', 'NEK8', 'SDCCAG8',
            'TMEM67', 'TMEM216', 'TMEM231', 'TMEM237', 'TMEM107', 'TCTN1', 'TCTN2',
            'TCTN3', 'B9D1', 'B9D2',
            'AHI1', 'CC2D2A', 'INPP5E', 'MKS3',
            'PKD1', 'PKD2', 'PKHD1', 'IFT80', 'WDR19',
            'DNAH5', 'DNAH11', 'DNAI1', 'DNAI2', 'DNAAF1', 'DNAAF2', 'DNAAF3',
            'CCDC39', 'CCDC40', 'RSPH1', 'RSPH4A', 'RSPH9',
            'OFD1', 'TBC1D32', 'C2CD3', 'KIAA0586',
        },
        'actionability': 'tolvaptan for ADPKD (PKD1/2); supportive otherwise (vision, renal surveillance, cognitive support). Setmelanotide for BBS-related obesity (BBS1/BBS10).',
        'evidence': 'emerging',
    },
    'tubulinopathy': {
        'system': 'cilia_cytoskeleton',
        'pathway': 'microtubule cytoskeleton (tubulin)',
        'state': 'structural disruption',
        # Tubulin-gene malformations of cortical development: lissencephaly,
        # polymicrogyria, basal-ganglia dysmorphism, cerebellar/brainstem
        # hypoplasia, plus the microtubule motors that phenocopy them.
        'genes': {
            'TUBA1A', 'TUBA8', 'TUBB', 'TUBB2A', 'TUBB2B', 'TUBB3', 'TUBB4A',
            'TUBB5', 'TUBG1', 'TUBA4A', 'KIF2A', 'KIF5C', 'KIF11', 'DYNC1H1',
            'CTNNB1', 'MAP1B',
        },
        'actionability': 'supportive — seizure and spasticity management, developmental support. No targeted therapy; genotype guides prognosis and recurrence counselling.',
        'evidence': 'supportive_only',
    },
    'centrosomopathy': {
        'system': 'cilia_cytoskeleton',
        'pathway': 'centrosome / spindle / cell-division control',
        'state': 'structural disruption',
        # Primary (autosomal-recessive) microcephaly + microcephalic
        # primordial dwarfism. Overlaps ciliopathy at the centriole.
        'genes': {
            'ASPM', 'WDR62', 'CENPJ', 'CEP135', 'CEP152', 'CEP63', 'CDK5RAP2',
            'MCPH1', 'STIL', 'PLK4', 'KNL1', 'CENPE', 'CEP63', 'NIN', 'PCNT',
            'CEP215', 'SASS6', 'RTTN', 'WDR4',
        },
        'actionability': 'supportive — neurodevelopmental and growth support, surveillance for associated features. No disease-modifying therapy.',
        'evidence': 'supportive_only',
    },

    # ── 遺伝子発現装置系 ─────────────────────────────────────────────────
    'chromatinopathy': {
        'system': 'gene_expression',
        'pathway': 'chromatin modification / remodeling / transcription',
        'state': 'epigenetic dysregulation',
        # Writers/erasers/readers/remodelers behind Kabuki, CHARGE,
        # Rubinstein-Taybi, Sotos, and the broad "chromatinopathy" DD group.
        'genes': {
            'KMT2D', 'KDM6A', 'CREBBP', 'EP300', 'ARID1A', 'ARID1B', 'SMARCA4',
            'SMARCB1', 'SMARCA2', 'SMARCE1', 'SMARCC2', 'CHD7', 'CHD8', 'CHD2',
            'KMT2A', 'KMT2C', 'NSD1', 'NSD2', 'SETD2', 'SETD5', 'EZH2', 'EHMT1',
            'DNMT3A', 'DNMT3B', 'KAT6A', 'KAT6B', 'ASH1L', 'KANSL1', 'ARID2',
        },
        'actionability': 'supportive — multidisciplinary developmental, cardiac, and feeding support. Episignature testing aids diagnosis. No approved targeted therapy, though HDAC/epigenetic modulators are under investigation.',
        'evidence': 'supportive_only',
    },
    'cohesinopathy': {
        'system': 'gene_expression',
        'pathway': 'cohesin complex / chromosome architecture',
        'state': 'loss of function',
        # Cornelia de Lange spectrum + Roberts syndrome.
        'genes': {
            'NIPBL', 'SMC1A', 'SMC3', 'RAD21', 'HDAC8', 'STAG1', 'STAG2',
            'BRD4', 'ESCO2', 'ANKRD11',
        },
        'actionability': 'supportive — growth, feeding (GERD), cardiac, and limb-anomaly management; behavioural support. No targeted therapy.',
        'evidence': 'supportive_only',
    },
    'condensinopathy': {
        'system': 'gene_expression',
        'pathway': 'condensin complex / chromosome condensation',
        'state': 'loss of function',
        # Severe microcephaly + neurodevelopmental disorder (research-leaning).
        'genes': {
            'NCAPG2', 'NCAPD2', 'NCAPH', 'NCAPD3', 'NCAPG', 'NCAPH2', 'SMC2', 'SMC4',
        },
        'actionability': 'supportive — neurodevelopmental and growth support. Research-stage concept; no targeted therapy.',
        'evidence': 'supportive_only',
    },
    'spliceosomopathy': {
        'system': 'gene_expression',
        'pathway': 'pre-mRNA spliceosome',
        'state': 'splicing dysfunction',
        # Craniofacial spliceosomopathies (mandibulofacial dysostosis,
        # Nager) + myelodysplasia/retinopathy splice-factor genes.
        'genes': {
            'SF3B4', 'EFTUD2', 'SNRPB', 'TXNL4A', 'EIF4A3', 'PUF60', 'SF3B1',
            'SRSF2', 'U2AF1', 'ZRSR2', 'RBM8A', 'SNRPE', 'PRPF8', 'PRPF31',
            'PRPF3', 'PRPF4', 'SNRNP200', 'CWC27',
        },
        'actionability': 'supportive — craniofacial reconstruction, airway and feeding management; retinopathy surveillance; MDS/leukemia monitoring for somatic splice-factor variants.',
        'evidence': 'supportive_only',
    },
    'ribosomopathy': {
        'system': 'gene_expression',
        'pathway': 'ribosome biogenesis / translation',
        'state': 'loss of function',
        # Diamond-Blackfan anemia, Shwachman-Diamond, Treacher Collins,
        # cartilage-hair hypoplasia.
        'genes': {
            'RPS19', 'RPL5', 'RPL11', 'RPL35A', 'RPS26', 'RPS24', 'RPS17', 'RPS7',
            'RPS10', 'RPL26', 'RPS29', 'RPS28', 'RPL15', 'RPL18', 'RPS15A',
            'SBDS', 'EFL1', 'DNAJC21', 'SRP54', 'TCOF1', 'POLR1A', 'POLR1B',
            'POLR1C', 'POLR1D', 'RMRP',
        },
        'actionability': 'corticosteroids and transfusion for DBA (some respond to leucine); HSCT for transfusion-dependent or marrow-failure cases; cancer surveillance. Pre-symptomatic dx guides marrow monitoring.',
        'evidence': 'strong',
    },
    'aminoacyl_tRNA_synthetase_disorder': {
        'system': 'gene_expression',
        'pathway': 'cytoplasmic tRNA charging / translation',
        'state': 'loss of function',
        # Cytoplasmic ARS (ARSopathy / translatopathy). Mitochondrial ARS2
        # genes are deliberately kept under mitochondriopathy.
        'genes': {
            'AARS1', 'CARS1', 'DARS1', 'EPRS1', 'GARS1', 'HARS1', 'IARS1',
            'KARS1', 'LARS1', 'MARS1', 'NARS1', 'PARS1', 'QARS1', 'RARS1',
            'SARS1', 'TARS1', 'VARS1', 'WARS1', 'YARS1', 'MARS1', 'AIMP1', 'AIMP2',
        },
        'actionability': 'supportive — leukodystrophy / peripheral-neuropathy management; some recessive ARS defects respond to high-dose supplementation of the cognate amino acid (under study).',
        'evidence': 'limited',
    },
    'telomeropathy': {
        'system': 'gene_expression',
        'pathway': 'telomere maintenance',
        'state': 'telomere attrition',
        # Telomere biology disorders: dyskeratosis congenita, pulmonary
        # fibrosis, bone-marrow failure, liver disease, cancer predisposition.
        'genes': {
            'TERT', 'DKC1', 'TINF2', 'RTEL1', 'PARN', 'NHP2', 'NOP10', 'WRAP53',
            'CTC1', 'STN1', 'NAF1', 'ACD', 'POT1', 'ZCCHC8', 'NPM1', 'RPA1',
        },
        'actionability': 'androgens (danazol) can improve cytopenias; HSCT (reduced-intensity, telomere-aware) for marrow failure; lung/liver transplant for organ failure. Avoid standard-intensity conditioning. Cancer surveillance.',
        'evidence': 'strong',
    },
    'nucleoporopathy': {
        'system': 'gene_expression',
        'pathway': 'nuclear pore complex / nucleocytoplasmic transport',
        'state': 'transport dysfunction',
        # Steroid-resistant nephrotic syndrome, microcephaly, NDD, ALS-linked.
        'genes': {
            'NUP62', 'NUP88', 'NUP93', 'NUP107', 'NUP133', 'NUP155', 'NUP160',
            'NUP205', 'NUP214', 'RANBP2', 'NUP50', 'NDC1', 'AAAS', 'GLE1', 'TPR',
            'NUP85', 'NUP37', 'NUP98',
        },
        'actionability': 'supportive — nephrotic syndrome in NUP-related disease is typically steroid-resistant; manage proteinuria/renal failure, consider transplant. No targeted therapy.',
        'evidence': 'supportive_only',
    },
    'nuclear_speckleopathy': {
        'system': 'gene_expression',
        'pathway': 'nuclear speckle / RNA-processing condensate',
        'state': 'RNA-processing dysfunction',
        # ZTTK (SON), NKAP-related, TARP — proposed NDD group.
        'genes': {
            'SON', 'NKAP', 'SRRM2', 'RBM8A', 'LUC7L3',
        },
        'actionability': 'supportive — developmental, cardiac, and feeding support. Emerging research concept; no targeted therapy.',
        'evidence': 'supportive_only',
    },
    'DNA_repair_disorder': {
        'system': 'gene_expression',
        'pathway': 'DNA damage response and repair',
        'state': 'repair deficiency',
        # MMR + HR + NHEJ + nucleotide-excision + interstrand-crosslink + BER.
        'genes': {
            'BRCA1', 'BRCA2', 'PALB2', 'BARD1', 'BRIP1', 'RAD51', 'RAD51C', 'RAD51D',
            'RAD52', 'RAD54L', 'XRCC2', 'XRCC3', 'NBN', 'MRE11', 'RAD50',
            'ATM', 'ATR', 'CHEK1', 'CHEK2', 'TP53', 'TP53BP1',
            'MLH1', 'MSH2', 'MSH3', 'MSH6', 'PMS2', 'EPCAM',
            'XPA', 'XPC', 'ERCC1', 'ERCC2', 'ERCC3', 'ERCC4', 'ERCC5', 'ERCC6',
            'ERCC8', 'DDB1', 'DDB2', 'XPF',
            'FANCA', 'FANCB', 'FANCC', 'FANCD2', 'FANCE', 'FANCF', 'FANCG', 'FANCI',
            'FANCL', 'FANCM',
            'BLM', 'WRN', 'RECQL4', 'RECQL5',
            'LIG1', 'LIG3', 'LIG4', 'XRCC1', 'XRCC4', 'XRCC5', 'XRCC6',
            'NHEJ1', 'PRKDC', 'POLG', 'POLE', 'POLD1', 'POLH',
        },
        'actionability': 'PARP inhibitors (olaparib, talazoparib) for BRCA1/2/PALB2 cancers; cancer surveillance protocols; AVOID radiation/radiomimetic chemo in ATM/NBN; cancer immunotherapy in MMR-deficient tumours.',
        'evidence': 'strong',
    },

    # ── 結合組織・細胞外基質系 ───────────────────────────────────────────
    'collagenopathy': {
        'system': 'connective_ecm',
        'pathway': 'collagen synthesis / assembly',
        'state': 'structural deficiency',
        # Osteogenesis imperfecta, Ehlers-Danlos, Stickler, chondrodysplasias,
        # COL4-related (Alport / small-vessel disease).
        'genes': {
            'COL1A1', 'COL1A2', 'COL2A1', 'COL3A1', 'COL5A1', 'COL5A2',
            'COL4A1', 'COL4A2', 'COL4A3', 'COL4A4', 'COL4A5',
            'COL6A1', 'COL6A2', 'COL6A3', 'COL9A1', 'COL9A2', 'COL9A3',
            'COL10A1', 'COL11A1', 'COL11A2', 'COL12A1',
            'CRTAP', 'P3H1', 'PPIB', 'PLOD1', 'PLOD3', 'FKBP10', 'SERPINH1',
            'SERPINF1', 'BMP1', 'SP7', 'WNT1', 'TMEM38B',
        },
        'actionability': 'bisphosphonates for OI bone fragility; investigational anti-sclerostin / anti-TGFβ for OI; vascular surveillance and blood-pressure control for vascular EDS (COL3A1) and COL4A1/2; renal/audiology follow-up for Alport (COL4A3-5), where RAAS blockade slows progression.',
        'evidence': 'emerging',
    },
    'fibrillinopathy': {
        'system': 'connective_ecm',
        'pathway': 'fibrillin microfibril / TGF-β regulation',
        'state': 'structural deficiency',
        # Marfan, Beals (congenital contractural arachnodactyly), and the
        # microfibril-associated ectopia-lentis / aneurysm genes.
        'genes': {
            'FBN1', 'FBN2', 'LTBP2', 'LTBP3', 'LTBP4', 'ADAMTSL4', 'ADAMTS10',
            'ADAMTS17', 'ADAMTSL2',
        },
        'actionability': 'beta-blockers / losartan (ARB) to slow aortic-root dilatation in Marfan; aortic surveillance and prophylactic root replacement; lens/ophthalmic management; activity restriction. TGF-β pathway is the therapeutic rationale for ARBs.',
        'evidence': 'strong',
    },
    'elastinopathy': {
        'system': 'connective_ecm',
        'pathway': 'elastic fiber assembly',
        'state': 'structural deficiency',
        # Supravalvular aortic stenosis (ELN), cutis laxa spectrum.
        'genes': {
            'ELN', 'FBLN5', 'EFEMP2', 'FBLN4', 'LOX', 'ATP6V0A2', 'ATP7A',
            'PYCR1', 'ALDH18A1', 'LTBP4',
        },
        'actionability': 'cardiovascular surveillance and intervention for supravalvular aortic stenosis / arterial stenoses; supportive skin and connective-tissue care for cutis laxa. No targeted therapy for the elastin defect itself.',
        'evidence': 'supportive_only',
    },
    'linkeropathy': {
        'system': 'connective_ecm',
        'pathway': 'proteoglycan GAG-linker (tetrasaccharide) synthesis',
        'state': 'glycosaminoglycan linker deficiency',
        # XYLT/B4GALT7/B3GALT6/B3GAT3/FAM20B — linker-region defects giving
        # spondylo-/Larsen-like skeletal dysplasia + EDS-like laxity.
        'genes': {
            'XYLT1', 'XYLT2', 'B4GALT7', 'B3GALT6', 'B3GAT3', 'FAM20B', 'SLC35B2',
            'CHSY1', 'CANT1', 'IMPAD1',
        },
        'actionability': 'supportive — skeletal/orthopaedic management of dysplasia, dislocations and scoliosis; cardiac and ophthalmic surveillance. No targeted therapy.',
        'evidence': 'supportive_only',
    },
    'dystroglycanopathy': {
        'system': 'connective_ecm',
        'pathway': 'alpha-dystroglycan O-mannosyl glycosylation',
        'state': 'glycosylation deficiency',
        # Congenital muscular dystrophy + brain (cobblestone) + eye
        # (Walker-Warburg, MEB, Fukuyama). Sits at the ECM-muscle interface.
        'genes': {
            'POMT1', 'POMT2', 'POMGNT1', 'POMGNT2', 'FKTN', 'FKRP', 'LARGE1',
            'CRPPA', 'ISPD', 'B3GALNT2', 'B4GAT1', 'GMPPB', 'DAG1', 'RXYLT1',
            'TMEM5', 'POMK', 'DPM1', 'DPM2', 'DPM3', 'DOLK',
        },
        'actionability': 'supportive — respiratory and cardiac surveillance, contractures, seizures and vision care. No approved targeted therapy; ribitol/CDP-ribitol substrate supplementation under investigation for FKRP.',
        'evidence': 'limited',
    },
    'glycosylation_CDG': {
        'system': 'connective_ecm',
        'pathway': 'protein N-/O-glycosylation and related glycan pathways',
        'state': 'glycosylation deficiency',
        # Congenital disorders of glycosylation (N-linked, O-linked, COG,
        # V-ATPase/Golgi-homeostasis subtypes).
        'genes': {
            'PMM2', 'MPI', 'ALG1', 'ALG2', 'ALG3', 'ALG6', 'ALG8', 'ALG9',
            'ALG11', 'ALG12', 'ALG13', 'MGAT2', 'MOGS', 'MAN1B1', 'SLC35A2',
            'SLC35C1', 'SLC35A1', 'COG1', 'COG2', 'COG4', 'COG5', 'COG6', 'COG7',
            'COG8', 'ATP6AP1', 'B4GALT1', 'TMEM199', 'CCDC115', 'PGM1', 'PGM3',
            'SRD5A3', 'DOLK', 'DPAGT1', 'DPM1',
        },
        'actionability': 'mannose for MPI-CDG; galactose for PGM1-CDG and SLC35A2-CDG (some); fucose for SLC35C1-CDG; otherwise multisystem supportive care (coagulation, endocrine, hepatic, cardiac). A few subtypes are dramatically diet-responsive.',
        'evidence': 'emerging',
    },
    'GPI_anchoropathy': {
        'system': 'connective_ecm',
        'pathway': 'GPI-anchor biosynthesis / remodeling',
        'state': 'GPI-anchor deficiency',
        # Inherited GPI-deficiency: early epileptic encephalopathy,
        # hyperphosphatasia-MR (Mabry), facial/skeletal features.
        'genes': {
            'PIGA', 'PIGB', 'PIGC', 'PIGG', 'PIGH', 'PIGL', 'PIGM', 'PIGN',
            'PIGO', 'PIGP', 'PIGQ', 'PIGS', 'PIGT', 'PIGV', 'PIGW', 'PIGY',
            'PGAP1', 'PGAP2', 'PGAP3', 'GPAA1',
        },
        'actionability': 'supportive — epilepsy management (pyridoxine trial in some); a few PIGV/PIGO/PGAP3 cases show partial response to pyridoxine. Developmental and skeletal support otherwise.',
        'evidence': 'limited',
    },

    # ── 興奮性・収縮系 ───────────────────────────────────────────────────
    'channelopathy': {
        'system': 'excitability_contraction',
        'pathway': 'voltage- or ligand-gated ion channels',
        'state': 'gain or loss of function',
        # Cardiac + neurological channelopathy genes. Excludes calcium-
        # handling proteins that are not strictly channels (e.g. CASQ2)
        # though some panels include them.
        'genes': {
            'SCN1A', 'SCN2A', 'SCN3A', 'SCN8A', 'SCN9A', 'SCN1B', 'SCN2B', 'SCN4A',
            'SCN5A', 'SCN10A', 'SCN11A',
            'KCNQ1', 'KCNQ2', 'KCNQ3', 'KCNQ4', 'KCNQ5', 'KCNH2', 'KCNH1',
            'KCNJ2', 'KCNJ5', 'KCNJ8', 'KCNJ10', 'KCNJ11', 'KCNE1', 'KCNE2',
            'KCNE3', 'KCNA1', 'KCNA2', 'KCNB1', 'KCNC1', 'KCNC2', 'KCND2',
            'KCND3', 'KCNT1', 'KCNT2', 'KCNMA1', 'KCNN3',
            'CACNA1A', 'CACNA1C', 'CACNA1D', 'CACNA1E', 'CACNA1F', 'CACNA1G',
            'CACNA1H', 'CACNA1S', 'CACNB2', 'CACNB4',
            'CLCN1', 'CLCN2', 'CLCN4', 'CLCN5', 'CLCN6', 'CLCN7', 'CLCNKA', 'CLCNKB',
            'RYR1', 'RYR2', 'HCN1', 'HCN2', 'HCN4',
            'CNGA1', 'CNGA3', 'CNGB1', 'CNGB3', 'TRPC6', 'TRPM4', 'TRPV4',
            'GRIN1', 'GRIN2A', 'GRIN2B', 'GRIN2D', 'GABRA1', 'GABRA2', 'GABRB2',
            'GABRB3', 'GABRG2',
        },
        'actionability': 'sodium-channel blockers (cardiac LQT3, SCN5A); avoid sodium-channel blockers in SCN1A-Dravet; quinidine for SCN8A/KCNT1 trial; class-specific antiepileptics. Acetazolamide for episodic ataxia / hyperPP/hypoPP.',
        'evidence': 'strong',
    },
    'sarcomeropathy': {
        'system': 'excitability_contraction',
        'pathway': 'sarcomere contractile apparatus',
        'state': 'gain or loss of function',
        # Hypertrophic / dilated cardiomyopathy + distal arthrogryposis.
        'genes': {
            'MYH7', 'MYH6', 'MYBPC3', 'TNNT2', 'TNNI3', 'TPM1', 'ACTC1', 'MYL2',
            'MYL3', 'TNNC1', 'TTN', 'CSRP3', 'MYOZ2', 'PLN', 'NEXN',
            'MYH3', 'TNNT3', 'TNNI2', 'TPM2', 'MYBPC1',
        },
        'actionability': 'mavacamten (cardiac myosin inhibitor) for obstructive HCM; standard HF therapy for DCM; ICD for arrhythmic risk; avoid competitive sport in sarcomeric HCM. Cascade family screening.',
        'evidence': 'strong',
    },
    'actinopathy_myosinopathy': {
        'system': 'excitability_contraction',
        'pathway': 'actin / non-sarcomeric myosin cytoskeleton',
        'state': 'structural disruption',
        # Congenital myopathies (nemaline), distal arthrogryposis, smooth-
        # muscle and vascular actinopathies, MYH9-related disease.
        'genes': {
            'ACTA1', 'ACTA2', 'ACTG2', 'ACTB', 'ACTG1', 'MYH2', 'MYH8', 'MYH9',
            'MYH11', 'MYH14', 'MYO5B', 'MYO5A', 'NEB', 'TPM3', 'TNNT1', 'KLHL40',
            'KLHL41', 'CFL2',
        },
        'actionability': 'supportive — respiratory and feeding support in congenital myopathy; vascular surveillance for ACTA2/MYH11 aortopathy; platelet/renal/hearing management in MYH9-related disease. Largely no targeted therapy.',
        'evidence': 'supportive_only',
    },
    'dystrophinopathy': {
        'system': 'excitability_contraction',
        'pathway': 'dystrophin / sarcolemmal membrane stability',
        'state': 'loss of function',
        'genes': {
            'DMD',
        },
        'actionability': 'corticosteroids (deflazacort/prednisone) standard; exon-skipping ASOs (eteplirsen, golodirsen, casimersen, viltolarsen) for amenable DMD deletions; delandistrogene moxeparvovec (micro-dystrophin gene therapy); ataluren for nonsense variants (EU). Cardiac (ACEi/BB) and respiratory surveillance.',
        'evidence': 'strong',
    },
    'sarcoglycanopathy': {
        'system': 'excitability_contraction',
        'pathway': 'dystrophin-glycoprotein complex (sarcoglycans)',
        'state': 'loss of function',
        # Limb-girdle muscular dystrophy R3-R6.
        'genes': {
            'SGCA', 'SGCB', 'SGCG', 'SGCD', 'SGCE',
        },
        'actionability': 'supportive — physiotherapy, respiratory and cardiac surveillance (cardiomyopathy in SGCB/SGCD/SGCG). Gene-therapy trials ongoing for some subtypes. SGCE causes myoclonus-dystonia (distinct phenotype).',
        'evidence': 'limited',
    },
    'laminopathy': {
        'system': 'excitability_contraction',
        'pathway': 'nuclear lamina (lamin A/C network)',
        'state': 'structural disruption',
        # Emery-Dreifuss, LMNA-cardiomyopathy, lipodystrophy, progeria.
        'genes': {
            'LMNA', 'LMNB1', 'LMNB2', 'EMD', 'FHL1', 'TMEM43', 'SYNE1', 'SYNE2',
            'BANF1', 'ZMPSTE24', 'TOR1AIP1',
        },
        'actionability': 'early ICD for LMNA-cardiomyopathy (high SCD/conduction-disease risk — implant at lower threshold than other DCM); lonafarnib (farnesyltransferase inhibitor) for Hutchinson-Gilford progeria (ZMPSTE24/LMNA); metabolic management of lipodystrophy.',
        'evidence': 'strong',
    },
    'desmosomopathy': {
        'system': 'excitability_contraction',
        'pathway': 'desmosomal cell-cell adhesion',
        'state': 'loss of function',
        # Arrhythmogenic cardiomyopathy + cardiocutaneous (Naxos/Carvajal).
        'genes': {
            'DSP', 'DSG2', 'DSC2', 'PKP2', 'JUP', 'DSG1', 'DSG4', 'PKP1',
        },
        'actionability': 'exercise restriction (endurance sport accelerates ARVC); ICD for arrhythmic risk; antiarrhythmics/HF therapy; cascade screening. Skin/hair phenotype (Naxos/Carvajal) flags the cardiac risk early.',
        'evidence': 'strong',
    },

    # ── 細胞小器官・代謝・分解系 ─────────────────────────────────────────
    'mitochondriopathy': {
        'system': 'organelle_metabolism',
        'pathway': 'mitochondrial respiratory chain / mtDNA maintenance',
        'state': 'loss of function',
        # Nuclear-encoded OXPHOS + mtDNA maintenance. Excludes ALL mtDNA
        # genes (handled separately by mtDNA pipeline). Curated from
        # Mitocarta3 high-confidence + clinical mitochondriopathy panels.
        'genes': {
            'POLG', 'POLG2', 'TWNK', 'TYMP', 'DGUOK', 'MPV17', 'RRM2B', 'SUCLA2',
            'SUCLG1', 'OPA1', 'OPA3', 'MFN2', 'GFM1', 'TSFM', 'TUFM', 'EFG1',
            'NDUFA1', 'NDUFA2', 'NDUFA9', 'NDUFA10', 'NDUFA11', 'NDUFA12', 'NDUFA13',
            'NDUFAF1', 'NDUFAF2', 'NDUFAF3', 'NDUFAF4', 'NDUFAF5', 'NDUFAF6',
            'NDUFB3', 'NDUFB9', 'NDUFB11', 'NDUFS1', 'NDUFS2', 'NDUFS3', 'NDUFS4',
            'NDUFS6', 'NDUFS7', 'NDUFS8', 'NDUFV1', 'NDUFV2', 'SDHA', 'SDHB',
            'SDHC', 'SDHD', 'SDHAF1', 'SDHAF2', 'BCS1L', 'UQCRB', 'UQCRQ', 'UQCRC2',
            'COX10', 'COX15', 'COX6B1', 'COX7B', 'SCO1', 'SCO2', 'SURF1', 'TACO1',
            'ATP5F1A', 'ATP5F1D', 'ATP5MD', 'TMEM70', 'ATPAF2', 'PDHA1', 'PDHB',
            'DLD', 'DLAT', 'PDX1', 'PDP1', 'HIBCH',
            'AARS2', 'CARS2', 'DARS2', 'EARS2', 'FARS2', 'GARS', 'HARS2', 'IARS2',
            'KARS', 'LARS2', 'MARS2', 'NARS2', 'PARS2', 'RARS2', 'SARS2', 'TARS2',
            'VARS2', 'WARS2', 'YARS2',
            'CHCHD10', 'COA5', 'COA6', 'COA7', 'COQ2', 'COQ4', 'COQ6', 'COQ7',
            'COQ8A', 'COQ8B', 'COQ9', 'PDSS1', 'PDSS2',
        },
        'actionability': 'CoQ10, vitamin cocktail (riboflavin, thiamine, biotin) — limited evidence; idebenone licensed for LHON. Avoid valproate (POLG). EPI-743 in trial. Disease-specific surveillance.',
        'evidence': 'limited',
    },
    'peroxisomopathy': {
        'system': 'organelle_metabolism',
        'pathway': 'peroxisome biogenesis / β-oxidation',
        'state': 'loss of function',
        # Zellweger spectrum (PEX) + single-enzyme (ABCD1 X-ALD, etc.).
        'genes': {
            'PEX1', 'PEX2', 'PEX3', 'PEX5', 'PEX6', 'PEX7', 'PEX10', 'PEX11B',
            'PEX12', 'PEX13', 'PEX14', 'PEX16', 'PEX19', 'PEX26',
            'ABCD1', 'ACOX1', 'HSD17B4', 'AMACR', 'PHYH', 'AGPS', 'GNPAT', 'FAR1',
        },
        'actionability': 'HSCT for early cerebral X-ALD (ABCD1) before symptoms; elivaldogene (Lenti-D gene therapy) for cerebral ALD; adrenal-insufficiency surveillance and steroid replacement in X-ALD; supportive multisystem care for Zellweger spectrum.',
        'evidence': 'strong',
    },
    'lysosomal_storage_disease': {
        'system': 'organelle_metabolism',
        'pathway': 'lysosomal hydrolysis / catabolism',
        'state': 'substrate accumulation',
        # Curated from international LSD panels (ICD-10 E75.x + selected
        # E76.x, plus mucopolysaccharidoses and lipidoses).
        'genes': {
            'GBA', 'GLA', 'HEXA', 'HEXB', 'GAA', 'IDS', 'IDUA', 'SMPD1', 'NPC1',
            'NPC2', 'ARSA', 'ARSB', 'GALC', 'GALNS', 'GLB1', 'GNS', 'GUSB',
            'HGSNAT', 'NAGLU', 'SGSH', 'NEU1', 'PSAP', 'CTSA', 'CTSD', 'CTSK',
            'CLN1', 'CLN2', 'CLN3', 'CLN5', 'CLN6', 'CLN7', 'CLN8', 'TPP1',
            'PPT1', 'CTSF', 'GRN', 'KCTD7', 'MFSD8', 'ATP13A2',
            'ASAH1', 'ASPA', 'SUMF1', 'NAGA', 'FUCA1', 'MAN2B1', 'MANBA',
            'AGA', 'GNPTAB', 'GNPTG', 'MCOLN1', 'LAMP2', 'SLC17A5',
            'LIPA', 'LMBRD1', 'LRRK2',
        },
        'actionability': 'enzyme replacement therapy (ERT) for Gaucher (imiglucerase), Fabry (agalsidase), Pompe (alglucosidase), MPS-I/II/IV/VI/VII; substrate reduction therapy (miglustat, eliglustat); HSCT for some. Pre-symptomatic dx changes prognosis dramatically.',
        'evidence': 'strong',
    },
    'proteasomopathy': {
        'system': 'organelle_metabolism',
        'pathway': 'ubiquitin-proteasome protein degradation',
        'state': 'protein-degradation failure',
        # Proteasome-associated autoinflammatory syndromes (PRAAS/CANDLE).
        'genes': {
            'PSMB8', 'PSMB9', 'PSMB10', 'PSMB4', 'PSMA3', 'POMP', 'PSMG2', 'PSMB7',
        },
        'actionability': 'JAK inhibitors (baricitinib, ruxolitinib) for PRAAS/CANDLE autoinflammation — the proteasome defect drives a type-I interferon signature (overlaps interferonopathy). Steroids partially effective.',
        'evidence': 'emerging',
    },
    'autophagopathy': {
        'system': 'organelle_metabolism',
        'pathway': 'autophagy / intracellular degradation-recycling',
        'state': 'autophagy dysfunction',
        # Single-gene autophagy disorders: Vici (EPG5), BPAN (WDR45),
        # AP-4 / SPG-related complex spastic paraplegia.
        'genes': {
            'EPG5', 'WDR45', 'WDR45B', 'ATG7', 'ATG5', 'SQSTM1', 'TECPR2',
            'SPG11', 'ZFYVE26', 'AP4B1', 'AP4E1', 'AP4M1', 'AP4S1', 'VPS13D',
        },
        'actionability': 'supportive — neurodevelopmental, spasticity, epilepsy and immune support. BPAN (WDR45) develops parkinsonism-dystonia with brain iron in adulthood. Research-stage concept; no targeted therapy.',
        'evidence': 'supportive_only',
    },
    'golgipathy': {
        'system': 'organelle_metabolism',
        'pathway': 'Golgi trafficking / modification',
        'state': 'trafficking dysfunction',
        # Golgi-trafficking disorders (ARF3, GORAB gerodermia, TRAPP-opathies,
        # TMEM251). COG subtypes are kept under glycosylation_CDG.
        'genes': {
            'ARF3', 'GORAB', 'TMEM251', 'TRAPPC9', 'TRAPPC11', 'TRAPPC2',
            'TRAPPC6B', 'COG4', 'GOLGA2', 'SCYL2',
        },
        'actionability': 'supportive — neurodevelopmental, skeletal and connective-tissue management depending on subtype. Research-stage concept; no targeted therapy.',
        'evidence': 'supportive_only',
    },

    # ── 免疫・炎症系 ─────────────────────────────────────────────────────
    'interferonopathy': {
        'system': 'immune_inflammation',
        'pathway': 'type-I interferon production / sensing / signaling',
        'state': 'chronic interferon overactivation',
        # Aicardi-Goutières + STING-associated vasculopathy + related.
        'genes': {
            'TREX1', 'RNASEH2A', 'RNASEH2B', 'RNASEH2C', 'SAMHD1', 'ADAR',
            'IFIH1', 'STING1', 'DDX58', 'USP18', 'ISG15', 'ACP5', 'DNASE2',
            'LSM11', 'RNU7-1', 'POLA1', 'ATAD3A',
        },
        'actionability': 'JAK inhibitors (baricitinib, ruxolitinib, tofacitinib) reduce the interferon signature and can improve skin/lung/neurologic disease in AGS / SAVI; reverse-transcriptase inhibitors trialled in AGS. Interferon-signature score guides therapy.',
        'evidence': 'emerging',
    },
    'inflammasomopathy': {
        'system': 'immune_inflammation',
        'pathway': 'inflammasome / innate immune sensing',
        'state': 'inflammasome overactivation',
        # Periodic fever syndromes (CAPS, FMF, NLRC4-MAS, etc.).
        'genes': {
            'NLRP3', 'MEFV', 'NLRP1', 'NLRC4', 'NLRP12', 'MVK', 'TNFRSF1A',
            'PSTPIP1', 'NOD2', 'IL1RN', 'IL36RN', 'NLRP7',
        },
        'actionability': 'IL-1 blockade (anakinra, canakinumab, rilonacept) — highly effective for CAPS (NLRP3) and many inflammasomopathies; colchicine first-line for FMF (MEFV); IL-18/IL-1 directed therapy for NLRC4-MAS; TNF inhibition for TRAPS (TNFRSF1A).',
        'evidence': 'strong',
    },
    'complementopathy': {
        'system': 'immune_inflammation',
        'pathway': 'alternative complement pathway',
        'state': 'dysregulated activation',
        # aHUS, C3G, paroxysmal nocturnal hemoglobinuria predisposition,
        # hereditary angioedema is excluded (separate concept).
        'genes': {
            'CFH', 'CFI', 'CFB', 'C3', 'CFHR1', 'CFHR3', 'CFHR5', 'MCP', 'CD46',
            'THBD', 'DGKE', 'PLG', 'ADAMTS13',
        },
        'actionability': 'eculizumab / ravulizumab (anti-C5) — established for aHUS, PNH; pegcetacoplan (C3 inhibitor) for C3G/PNH. Plasma exchange in TTP (ADAMTS13).',
        'evidence': 'strong',
    },
    'immunoactinopathy': {
        'system': 'immune_inflammation',
        'pathway': 'immune-cell actin cytoskeleton remodeling',
        'state': 'cytoskeletal dysfunction',
        # Wiskott-Aldrich + DOCK/RAC/CDC42 actin-regulator immune defects.
        'genes': {
            'WAS', 'WIPF1', 'ARPC1B', 'DOCK8', 'DOCK2', 'RAC2', 'CDC42', 'WDR1',
            'MSN', 'CORO1A', 'ACTB', 'NCKAP1L',
        },
        'actionability': 'HSCT is curative for Wiskott-Aldrich and DOCK8 deficiency; gene therapy approved/trialled for WAS; infection prophylaxis, immunoglobulin, and autoimmunity management meanwhile. Some CDC42 (autoinflammatory) cases respond to IL-1 blockade.',
        'evidence': 'strong',
    },
    'STATopathy': {
        'system': 'immune_inflammation',
        'pathway': 'JAK-STAT cytokine signaling',
        'state': 'gain or loss of function',
        # STAT/JAK gain- and loss-of-function immune dysregulation.
        'genes': {
            'STAT1', 'STAT3', 'STAT5B', 'JAK1', 'JAK3', 'TYK2', 'STAT2', 'STAT6',
            'SOCS1', 'IL2RG',
        },
        'actionability': 'JAK inhibitors (ruxolitinib, baricitinib) for STAT1-GOF / STAT3-GOF; HSCT for severe combined or refractory disease; targeted biologics (e.g. anti-IL-6, abatacept) per phenotype; antifungal/antimicrobial prophylaxis for chronic mucocutaneous candidiasis (STAT1-GOF).',
        'evidence': 'emerging',
    },

    # ── 小分子代謝系 (IEM) ───────────────────────────────────────────────
    'aminoacidopathy': {
        'system': 'small_molecule_metabolism',
        'pathway': 'amino-acid metabolism',
        'state': 'metabolite accumulation / deficiency',
        # PKU + BH4, MSUD, homocystinuria, tyrosinemia, NKH.
        'genes': {
            'PAH', 'PTS', 'QDPR', 'GCH1', 'PCBD1', 'TAT', 'HPD', 'FAH', 'GLDC',
            'AMT', 'GCSH', 'BCKDHA', 'BCKDHB', 'DBT', 'CBS', 'MTHFR', 'MAT1A',
        },
        'actionability': 'dietary restriction (low-Phe for PKU, low-BCAA for MSUD); sapropterin (BH4) for responsive PKU; NTBC/nitisinone for tyrosinemia type 1; betaine/B6 for homocystinuria. Newborn-screening targets — pre-symptomatic treatment prevents disability.',
        'evidence': 'strong',
    },
    'organic_acidemia': {
        'system': 'small_molecule_metabolism',
        'pathway': 'organic-acid metabolism',
        'state': 'metabolite accumulation',
        # MMA, PA, IVA, GA1, MCC, B12 cofactor.
        'genes': {
            'MUT', 'MMAA', 'MMAB', 'MMADHC', 'MMACHC', 'PCCA', 'PCCB', 'IVD',
            'GCDH', 'HMGCL', 'MCCC1', 'MCCC2', 'ACAT1', 'HLCS', 'ETHE1',
        },
        'actionability': 'protein restriction + carnitine; hydroxocobalamin for B12-responsive MMA; biotin for HLCS; emergency "sick-day" regimen to prevent catabolic crises; liver/kidney transplant in selected MMA. Newborn-screening targets.',
        'evidence': 'strong',
    },
    'urea_cycle_disorder': {
        'system': 'small_molecule_metabolism',
        'pathway': 'urea cycle (ammonia detoxification)',
        'state': 'ammonia accumulation',
        'genes': {
            'CPS1', 'OTC', 'ASS1', 'ASL', 'ARG1', 'NAGS', 'SLC25A13', 'SLC25A15',
        },
        'actionability': 'nitrogen scavengers (sodium benzoate/phenylbutyrate, glycerol phenylbutyrate); protein restriction + arginine/citrulline; carglumic acid for NAGS; emergency hyperammonemia protocol (dialysis); liver transplant. Acute hyperammonemia is a neurologic emergency.',
        'evidence': 'strong',
    },
    'fatty_acid_oxidation_disorder': {
        'system': 'small_molecule_metabolism',
        'pathway': 'mitochondrial fatty-acid β-oxidation',
        'state': 'energy-substrate deficiency',
        'genes': {
            'ACADM', 'ACADVL', 'ACADS', 'ACADSB', 'ACAD9', 'HADHA', 'HADHB',
            'CPT1A', 'CPT2', 'SLC22A5', 'SLC25A20', 'ETFA', 'ETFB', 'ETFDH',
        },
        'actionability': 'avoid fasting; frequent feeds + cornstarch; carnitine for primary deficiency (SLC22A5); MCT-supplemented / low-long-chain-fat diet for LCHAD/VLCAD; triheptanoin for LC-FAOD; riboflavin for MADD (ETFDH). Newborn-screening targets.',
        'evidence': 'strong',
    },
    'glycogen_storage_disorder': {
        'system': 'small_molecule_metabolism',
        'pathway': 'glycogen synthesis / breakdown',
        'state': 'glycogen accumulation / glucose deficiency',
        # Hepatic + muscle GSD. Pompe (GAA) is kept under lysosomal_storage.
        'genes': {
            'G6PC1', 'SLC37A4', 'AGL', 'GBE1', 'PYGL', 'PYGM', 'PFKM', 'GYS2',
            'PHKA2', 'PHKB', 'PHKG2', 'PGAM2', 'ENO3', 'GYG1',
        },
        'actionability': 'cornstarch / continuous feeds to prevent hypoglycemia (hepatic GSD I/III); high-protein diet (GSD III); exercise modification and pre-exercise glucose (muscle GSD V/VII); liver transplant in selected cases.',
        'evidence': 'strong',
    },
    'cofactor_vitamin_metabolism_disorder': {
        'system': 'small_molecule_metabolism',
        'pathway': 'cofactor / vitamin biosynthesis and transport',
        'state': 'cofactor deficiency',
        # Biotin, thiamine, molybdenum cofactor, folate/B12 transport.
        'genes': {
            'BTD', 'MOCS1', 'MOCS2', 'GPHN', 'SLC19A3', 'SLC19A2', 'TPK1',
            'MTHFD1', 'FOLR1', 'SLC46A1', 'MMADHC',
        },
        'actionability': 'dramatic responders: biotin for biotinidase deficiency (BTD); thiamine for thiamine-responsive disorders (SLC19A3 biotin-thiamine-responsive basal ganglia disease, SLC19A2); folinic acid for cerebral folate (FOLR1); cPMP for MoCD type A (MOCS1). Treat early.',
        'evidence': 'strong',
    },
    'metal_metabolism_disorder': {
        'system': 'small_molecule_metabolism',
        'pathway': 'trace-metal homeostasis (copper / iron / zinc)',
        'state': 'metal accumulation / deficiency',
        'genes': {
            'ATP7B', 'ATP7A', 'HFE', 'SLC40A1', 'CP', 'SLC39A4', 'HAMP', 'HJV',
            'TFR2', 'SLC30A10',
        },
        'actionability': 'copper chelation (penicillamine/trientine) + zinc for Wilson (ATP7B); copper-histidine for Menkes (ATP7A, early); phlebotomy/chelation for hemochromatosis (HFE); zinc for acrodermatitis enteropathica (SLC39A4). Wilson is fully treatable if caught early.',
        'evidence': 'strong',
    },

    # ── 膜輸送系 ─────────────────────────────────────────────────────────
    'solute_carrier_transportopathy': {
        'system': 'membrane_transport',
        'pathway': 'SLC solute-carrier transport',
        'state': 'transport deficiency',
        # SLCopathy: GLUT1-DS, creatine, cystinuria, renal tubulopathies, etc.
        'genes': {
            'SLC2A1', 'SLC6A8', 'SLC7A7', 'SLC3A1', 'SLC7A9', 'SLC12A3',
            'SLC12A1', 'SLC4A1', 'SLC26A4', 'SLC2A2', 'SLC34A3', 'SLC34A1',
            'SLC25A1', 'SLC1A3', 'SLC5A2', 'SLC9A6', 'SLC16A2',
        },
        'actionability': 'ketogenic diet for GLUT1 deficiency (SLC2A1) — highly effective; creatine for SLC6A8 (limited); thiazide and electrolyte management for renal tubulopathies; substrate-specific dietary management. Transporter-specific.',
        'evidence': 'emerging',
    },
    'ABC_transporter_disorder': {
        'system': 'membrane_transport',
        'pathway': 'ATP-binding-cassette (ABC) transport',
        'state': 'transport deficiency',
        # CFTR, PXE, cholestasis (BSEP/MDR3), surfactant, Stargardt, KATP.
        'genes': {
            'CFTR', 'ABCC6', 'ABCB11', 'ABCB4', 'ABCA3', 'ABCA4', 'ABCC8',
            'ABCD4', 'ABCG5', 'ABCG8', 'ABCA1',
        },
        'actionability': 'CFTR modulators (elexacaftor/tezacaftor/ivacaftor) for cystic fibrosis (CFTR) — transformative; ursodeoxycholic acid / ileal bile-acid-transporter inhibitors for ABCB11/ABCB4 cholestasis; diazoxide for ABCC8 hyperinsulinism. Highly genotype-dependent.',
        'evidence': 'strong',
    },

    # ── 適応免疫系 (PID/IEI) ─────────────────────────────────────────────
    'severe_combined_immunodeficiency': {
        'system': 'adaptive_immunity',
        'pathway': 'T/B/NK lymphocyte development',
        'state': 'loss of function',
        # SCID + combined immunodeficiency core genes.
        'genes': {
            'IL2RG', 'JAK3', 'IL7R', 'RAG1', 'RAG2', 'DCLRE1C', 'ADA', 'PNP',
            'PTPRC', 'CD3D', 'CD3E', 'CD3G', 'CD247', 'ZAP70', 'AK2', 'LIG4',
            'NHEJ1', 'PRKDC',
        },
        'actionability': 'HSCT is curative and urgent (treat before infections); gene therapy (ADA-SCID approved, IL2RG/X-SCID trials); enzyme replacement (PEG-ADA) as a bridge; PCP prophylaxis + IVIG + avoid live vaccines. SCID is a pediatric emergency / newborn-screening target (TREC).',
        'evidence': 'strong',
    },
    'antibody_deficiency': {
        'system': 'adaptive_immunity',
        'pathway': 'B-cell maturation / immunoglobulin production',
        'state': 'loss or dysregulation of function',
        # Agammaglobulinemia, CVID, hyper-IgM, activated-PI3K-delta.
        'genes': {
            'BTK', 'CD19', 'CD79A', 'CD79B', 'CD81', 'TNFRSF13B', 'TNFRSF13C',
            'ICOS', 'AICDA', 'CD40LG', 'CD40', 'PIK3CD', 'PIK3R1', 'NFKB1',
            'NFKB2', 'TCF3',
        },
        'actionability': 'immunoglobulin replacement (IVIG/SCIG) + infection prophylaxis; PI3K-delta inhibitor (leniolisib) for activated-PI3K-delta syndrome (PIK3CD/PIK3R1); HSCT for CD40LG hyper-IgM. Treat to prevent bronchiectasis.',
        'evidence': 'strong',
    },

    # ── 血液・凝固系 ─────────────────────────────────────────────────────
    'hemoglobinopathy': {
        'system': 'hematopoietic_coagulation',
        'pathway': 'hemoglobin (globin chain) synthesis',
        'state': 'structural / quantitative defect',
        'genes': {
            'HBB', 'HBA1', 'HBA2', 'HBD', 'HBG1', 'HBG2',
        },
        'actionability': 'hydroxyurea + transfusion/chelation for sickle cell / thalassemia; voxelotor/crizanlizumab for SCD; gene therapy / gene editing (exa-cel, BCL11A) approved for SCD and β-thalassemia; HSCT curative.',
        'evidence': 'strong',
    },
    'coagulopathy': {
        'system': 'hematopoietic_coagulation',
        'pathway': 'coagulation cascade',
        'state': 'bleeding or thrombotic tendency',
        'genes': {
            'F8', 'F9', 'F2', 'F5', 'F7', 'F10', 'F11', 'F13A1', 'F13B', 'VWF',
            'FGA', 'FGB', 'FGG', 'SERPINC1', 'PROC', 'PROS1',
        },
        'actionability': 'factor replacement / emicizumab for hemophilia A (F8); gene therapy approved for hemophilia A (F8) and B (F9); desmopressin/VWF concentrate for VWD; anticoagulation for inherited thrombophilia (SERPINC1/PROC/PROS1). Avoid contact sport in severe bleeding disorders.',
        'evidence': 'strong',
    },
    'red_cell_membrane_enzyme_disorder': {
        'system': 'hematopoietic_coagulation',
        'pathway': 'red-cell membrane / glycolytic enzymes',
        'state': 'loss of function',
        'genes': {
            'SPTA1', 'SPTB', 'ANK1', 'EPB42', 'SLC4A1', 'G6PD', 'PKLR', 'GPI',
            'PGK1', 'HK1', 'ALDOA',
        },
        'actionability': 'mitapivat (PK activator) for PKLR pyruvate-kinase deficiency; avoid oxidative triggers / fava beans / specific drugs in G6PD deficiency; splenectomy for severe hereditary spherocytosis (SPTA1/SPTB/ANK1); transfusion/folate support.',
        'evidence': 'strong',
    },
    'platelet_disorder': {
        'system': 'hematopoietic_coagulation',
        'pathway': 'platelet formation / function',
        'state': 'loss of function',
        'genes': {
            'ITGA2B', 'ITGB3', 'GP1BA', 'GP1BB', 'GP9', 'RUNX1', 'ANKRD26',
            'WAS', 'MYH9', 'NBEAL2', 'FLI1',
        },
        'actionability': 'platelet transfusion for bleeding (Glanzmann ITGA2B/ITGB3, Bernard-Soulier GP1BA/B/GP9); antifibrinolytics; HSCT for severe; leukemia surveillance for RUNX1/ANKRD26 predisposition. Avoid antiplatelet drugs.',
        'evidence': 'emerging',
    },

    # ── 内分泌・ホルモン系 ───────────────────────────────────────────────
    'disorder_of_sex_development': {
        'system': 'endocrine_hormonal',
        'pathway': 'gonadal / genital development and androgen action',
        'state': 'hormone-action or development defect',
        'genes': {
            'AR', 'SRD5A2', 'NR5A1', 'SRY', 'HSD17B3', 'WT1', 'NR0B1', 'CYP17A1',
            'MAP3K1', 'DHH', 'WNT4', 'HSD3B2',
        },
        'actionability': 'individualized sex assignment with multidisciplinary team; hormone replacement; gonadectomy decisions for tumor risk (e.g. WT1, dysgenetic gonads); psychological support. Management is endocrine + surgical + psychosocial.',
        'evidence': 'emerging',
    },
    'congenital_adrenal_hyperplasia': {
        'system': 'endocrine_hormonal',
        'pathway': 'adrenal steroidogenesis',
        'state': 'hormone synthesis defect',
        'genes': {
            'CYP21A2', 'CYP11B1', 'CYP17A1', 'HSD3B2', 'STAR', 'POR', 'CYP11A1',
        },
        'actionability': 'glucocorticoid (+ mineralocorticoid/salt for salt-wasting) replacement; stress dosing; prenatal dexamethasone (controversial); newborn-screening target (21-hydroxylase/CYP21A2). Salt-wasting crisis is a neonatal emergency.',
        'evidence': 'strong',
    },
    'thyroid_dyshormonogenesis': {
        'system': 'endocrine_hormonal',
        'pathway': 'thyroid hormone synthesis',
        'state': 'hormone synthesis defect',
        'genes': {
            'TG', 'TPO', 'SLC5A5', 'DUOX2', 'DUOXA2', 'TSHR', 'PAX8', 'IYD',
        },
        'actionability': 'levothyroxine replacement — fully corrective if started early; newborn-screening target (congenital hypothyroidism). Untreated causes preventable intellectual disability.',
        'evidence': 'strong',
    },
    'monogenic_diabetes': {
        'system': 'endocrine_hormonal',
        'pathway': 'pancreatic β-cell function / insulin',
        'state': 'insulin secretion defect',
        # MODY + neonatal diabetes.
        'genes': {
            'HNF1A', 'HNF4A', 'HNF1B', 'GCK', 'INS', 'GATA6', 'ABCC8', 'KCNJ11',
            'PDX1', 'NEUROD1',
        },
        'actionability': 'sulfonylureas instead of insulin for HNF1A/HNF4A MODY and KCNJ11/ABCC8 neonatal diabetes (genotype changes therapy dramatically); no treatment needed for GCK-MODY; diet. A textbook case of genotype-directed treatment.',
        'evidence': 'strong',
    },

    # ── タンパク質恒常性・蓄積系 ─────────────────────────────────────────
    'tauopathy': {
        'system': 'proteostasis_aggregation',
        'pathway': 'tau (MAPT) aggregation',
        'state': 'protein aggregation',
        'genes': {
            'MAPT',
        },
        'actionability': 'supportive — no disease-modifying therapy approved; anti-tau ASOs and antibodies in trials. Genetic counselling for FTD-spectrum families (MAPT).',
        'evidence': 'supportive_only',
    },
    'synucleinopathy': {
        'system': 'proteostasis_aggregation',
        'pathway': 'alpha-synuclein (SNCA) aggregation',
        'state': 'protein aggregation',
        'genes': {
            'SNCA',
        },
        'actionability': 'supportive — standard Parkinson management (levodopa); SNCA-directed therapies in trials. SNCA triplication/missense gives early-onset familial PD/DLB.',
        'evidence': 'supportive_only',
    },
    'TDP43_FUS_proteinopathy': {
        'system': 'proteostasis_aggregation',
        'pathway': 'TDP-43 / FUS RNA-binding-protein aggregation',
        'state': 'protein aggregation',
        # ALS-FTD spectrum (excludes C9orf72 repeat — handled by repeat pipeline).
        'genes': {
            'TARDBP', 'FUS', 'TBK1', 'VCP', 'OPTN', 'UBQLN2', 'CHMP2B', 'SQSTM1',
            'HNRNPA1', 'MATR3',
        },
        'actionability': 'tofersen (ASO) for SOD1-ALS (related ALS gene); riluzole/edaravone for ALS broadly; multidisciplinary respiratory/nutritional support. FUS/TARDBP-targeted therapies in development.',
        'evidence': 'emerging',
    },
    'polyglutamine_disorder': {
        'system': 'proteostasis_aggregation',
        'pathway': 'polyglutamine (CAG-repeat) protein aggregation',
        'state': 'protein aggregation',
        # Coding CAG-repeat diseases. Repeat sizing is done by the repeat pipeline.
        'genes': {
            'HTT', 'ATXN1', 'ATXN2', 'ATXN3', 'ATXN7', 'ATN1', 'TBP', 'CACNA1A',
        },
        'actionability': 'supportive — symptomatic management of chorea (HTT), ataxia; HTT-lowering ASOs/siRNA in trials for Huntington. Repeat-length guides onset/severity and recurrence counselling (anticipation).',
        'evidence': 'emerging',
    },
    'prion_disease': {
        'system': 'proteostasis_aggregation',
        'pathway': 'prion protein (PRNP) misfolding',
        'state': 'protein aggregation',
        'genes': {
            'PRNP',
        },
        'actionability': 'supportive — no curative therapy; PRNP-lowering ASO in trials (notably for pre-symptomatic carriers). Genetic counselling for familial CJD/FFI/GSS.',
        'evidence': 'supportive_only',
    },
}


# Reverse index: gene → list of concept names.
def _build_gene_index():
    idx = {}
    for name, info in PATHWAY_CONCEPTS.items():
        for g in info['genes']:
            idx.setdefault(g, []).append(name)
    return idx


_GENE_INDEX = _build_gene_index()


# ── Gene-symbol alias resolution (HGNC renames) ──────────────────────────
# VEP annotates with the CURRENT symbol (e.g. MMUT) while a curated gene list
# may still use an older one (e.g. MUT); without this the gene silently drops
# to the GO-auto layer. data/gene_aliases.tsv (built by build_gene_aliases.py
# from dbNSFP old/other names) maps alias → curated symbol. Optional: absent
# file just means no alias resolution.
import os as _os_a  # noqa: E402

_ALIAS_TSV = _os_a.path.join(_os_a.path.dirname(__file__), '..', 'data', 'gene_aliases.tsv')
_GENE_ALIASES = None


def _load_gene_aliases():
    global _GENE_ALIASES
    if _GENE_ALIASES is not None:
        return _GENE_ALIASES
    idx = {}
    try:
        with open(_ALIAS_TSV, 'r', encoding='utf-8') as fh:
            fh.readline()  # header
            for line in fh:
                parts = line.rstrip('\n').split('\t')
                if len(parts) >= 2 and parts[0] and parts[1]:
                    idx[parts[0].strip().upper()] = parts[1].strip().upper()
    except FileNotFoundError:
        pass
    except Exception as _ex:  # pragma: no cover
        print(f'  WARN: gene_aliases load failed ({_ex})')
    _GENE_ALIASES = idx
    return idx


# Empty per-variant annotation — the column set this module guarantees.
EMPTY_ANNOTATION = {
    'Pathway_Concept': '',
    'Pathway_System': '',
    'Pathway_System_Desc': '',
    'Pathway_State': '',
    'Pathway_Pathway': '',
    'Pathway_Actionability': '',
    'Pathway_Evidence': '',
    # Auto (GO-derived) layer — filled from data/pathway_system_auto.tsv when
    # a gene has no curated concept. Always flagged so it is never mistaken
    # for a curated assignment.
    'Pathway_System_Auto': '',
    'Pathway_System_Auto_Conf': '',
    'Pathway_System_Auto_Source': '',
}

# ── Auto-classification layer (lazy-loaded) ──────────────────────────────
# Built offline by scripts/build_pathway_system_auto.py from dbNSFP GO terms
# + MitoCarta. Optional: if the TSV is absent the auto columns stay blank and
# only the curated layer is used.
import os as _os

_AUTO_TSV = _os.path.join(_os.path.dirname(__file__), '..', 'data', 'pathway_system_auto.tsv')
_AUTO_INDEX = None  # gene(upper) -> {'label','key','source','confidence'}


def _load_auto_index():
    global _AUTO_INDEX
    if _AUTO_INDEX is not None:
        return _AUTO_INDEX
    idx = {}
    try:
        with open(_AUTO_TSV, 'r', encoding='utf-8') as fh:
            header = fh.readline().rstrip('\n').split('\t')
            pos = {name: i for i, name in enumerate(header)}
            for line in fh:
                p = line.rstrip('\n').split('\t')
                if len(p) <= pos.get('confidence', 4):
                    continue
                g = p[pos['gene']].strip().upper()
                if g:
                    idx[g] = {
                        'label':      p[pos['system_label']],
                        'key':        p[pos['system_key']],
                        'source':     p[pos['source']],
                        'confidence': p[pos['confidence']],
                    }
    except FileNotFoundError:
        pass
    except Exception as _ex:  # pragma: no cover - defensive
        print(f'  WARN: pathway_system_auto load failed ({_ex})')
    _AUTO_INDEX = idx
    return idx


def system_auto_for_gene(gene):
    """Return the GO-derived auto system record for a gene, or None.

    Record: {'label', 'key', 'source', 'confidence'}. This is the lower-
    confidence fallback used only when the gene has no curated concept.
    """
    if not gene:
        return None
    return _load_auto_index().get(str(gene).strip().upper())


def concepts_for_gene(gene):
    """Return list of pathway concept names this gene belongs to (may be 0,
    1, or >=2). Returns [] when the gene is not in any curated concept."""
    if not gene:
        return []
    g = str(gene).strip().upper()
    hit = _GENE_INDEX.get(g)
    if hit is None:
        # try the HGNC-alias of an older curated symbol (e.g. MMUT → MUT)
        alias = _load_gene_aliases().get(g)
        if alias:
            hit = _GENE_INDEX.get(alias)
    return list(hit or ())


def concept_info(name):
    """Return the full concept record (system, state, actionability, ...) or None."""
    return PATHWAY_CONCEPTS.get(name)


def system_info(axis_key):
    """Return the system-axis record (label, desc) or None."""
    return SYSTEM_AXES.get(axis_key)


def axis_key_for_label(label):
    """Map a system-axis label back to its key (None if unknown)."""
    return SYSTEM_KEY_BY_LABEL.get(label)


def modalities_for_system(axis_key_or_label):
    """Return {'modalities': [...], 'note': str} for a system axis, or None.
    Accepts either the axis key or its label."""
    key = axis_key_or_label if axis_key_or_label in SYSTEM_MODALITIES else SYSTEM_KEY_BY_LABEL.get(axis_key_or_label)
    return SYSTEM_MODALITIES.get(key)


def system_match_score(patient_organs, axis_keys_or_labels):
    """Mechanistic concordance in [0,1]: fraction of the patient's observed
    organs that the candidate gene's system axis is expected to involve.

    patient_organs : iterable of organ labels (from organ_axis.organs_for_text
                     on the patient's HPO terms).
    axis_keys_or_labels : the gene's system axis/axes (keys or labels). The
                     best (max) overlap across axes is returned.
    Returns None when either side is empty (score not computable → neutral).
    """
    pset = {o for o in (patient_organs or []) if o}
    if not pset:
        return None
    best = None
    for a in (axis_keys_or_labels or []):
        key = a if a in SYSTEM_ORGAN_SIGNATURE else SYSTEM_KEY_BY_LABEL.get(a)
        sig = SYSTEM_ORGAN_SIGNATURE.get(key)
        if not sig:
            continue
        frac = len(pset & sig) / len(pset)
        if best is None or frac > best:
            best = frac
    return None if best is None else round(best, 3)


def genes_by_system():
    """Flat catalogue for a reference sheet: one row per (system, concept, gene),
    ordered by SYSTEM_AXES order → concept (insertion order) → gene (alpha).

    A gene that belongs to two concepts/systems (e.g. POLG) appears once per
    concept — that repetition is intentional, so the gene shows up under every
    cellular system it can break. Each row carries the axis label/desc, the
    '-opathy' concept, molecular state, evidence level, pathway, and
    actionability so the sheet is self-contained.
    """
    rows = []
    for axis_key, axis in SYSTEM_AXES.items():
        for cname, info in PATHWAY_CONCEPTS.items():
            if info.get('system') != axis_key:
                continue
            for g in sorted(info['genes']):
                rows.append({
                    'system_key':    axis_key,
                    'system':        axis['label'],
                    'system_desc':   axis['desc'],
                    'concept':       cname,
                    'state':         info['state'],
                    'pathway':       info['pathway'],
                    'evidence':      info['evidence'],
                    'actionability': info['actionability'],
                    'gene':          g,
                })
    return rows


def annotate_variant(gene):
    """Return a flat dict with the per-variant pathway-concept columns.

    Multi-concept genes (e.g. POLG appears in both mitochondriopathy and
    DNA_repair_disorder) are joined with ' | '. The two new columns describe
    *which cellular system is broken*:

      Pathway_System       — the system axis label(s) (病態軸), deduped & pipe-joined
      Pathway_System_Desc  — paragraph explaining what machine fails and how
                             the symptoms then present (joined by ' || ')

    Empty strings when no concept applies, so the columns survive Excel
    writing without nulls.
    """
    concepts = concepts_for_gene(gene)
    if not concepts:
        # No curated concept — fall back to the GO-derived auto layer so the
        # gene still gets a provisional system axis (clearly flagged).
        out = dict(EMPTY_ANNOTATION)
        auto = system_auto_for_gene(gene)
        if auto:
            out['Pathway_System_Auto'] = auto['label']
            out['Pathway_System_Auto_Conf'] = auto['confidence']
            out['Pathway_System_Auto_Source'] = auto['source']
        return out
    states = []
    pathways = []
    actions = []
    evidences = []
    system_labels = []
    system_descs = []
    for c in concepts:
        info = PATHWAY_CONCEPTS[c]
        states.append(info['state'])
        pathways.append(info['pathway'])
        actions.append(info['actionability'])
        evidences.append(info['evidence'])
        axis = SYSTEM_AXES.get(info.get('system'))
        if axis:
            system_labels.append(axis['label'])
            system_descs.append(axis['desc'])
    return {
        'Pathway_Concept': ' | '.join(concepts),
        'Pathway_System':  ' | '.join(dict.fromkeys(system_labels)),  # dedup, preserve order
        'Pathway_System_Desc': ' || '.join(dict.fromkeys(system_descs)),
        'Pathway_State':   ' | '.join(dict.fromkeys(states)),
        'Pathway_Pathway': ' | '.join(dict.fromkeys(pathways)),
        'Pathway_Actionability': ' || '.join(actions),               # double-pipe to keep clinical recs distinct
        'Pathway_Evidence': ' | '.join(dict.fromkeys(evidences)),
        # Curated wins → auto columns stay blank for curated genes.
        'Pathway_System_Auto': '',
        'Pathway_System_Auto_Conf': '',
        'Pathway_System_Auto_Source': '',
    }
