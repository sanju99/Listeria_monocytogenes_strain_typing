import os
import json
from groq import Groq
import pandas as pd
import argparse

parser = argparse.ArgumentParser()

parser.add_argument("-o", dest="output_dir", type=str, required=True, help='Output directory')

args = parser.parse_args()
output_dir = args.output_dir

output_file = f"{output_dir}/sample_sources.csv"

client = Groq(
    # api_key=os.environ["GROQ_API_KEY"],
    api_key="Xzbh5xQEEk97zu4jd5QFWGdyb3FYiFcU2p4Fp6NLuZFaSjg27en5",
    max_retries=5,
    timeout=10
)


def classify_source(isolation_source, source_type, epi_type):
    prompt = f"""
    Classify this Listeria isolate using all available metadata.

    isolation_source: {isolation_source}
    source_type: {source_type}
    epi_type: {epi_type}

    Assign exactly one category:
    - food: food products, including meat, dairy, produce, and food for human or animal consumption
    - environmental: soil, natural water, vegetation, agricultural environments, surfaces, and equipment
    - wastewater: sewage, wastewater, sewer systems, and wastewater treatment facilities
    - clinical: human clinical specimens or isolates associated with human infection
    - animal: samples collected directly from animals, including animal clinical specimens and tissues
    - unclassified: insufficient or ambiguous information

    Rules:
    - Use all available fields together.
    - Prioritize specific isolation_source information over broad metadata.
    - Distinguish food products from samples collected directly from animals.
    - RTE means ready to eat product, which is food.
    - Do not infer clinical solely from outbreak investigation.
    - Do not make unsupported assumptions.

    Return only valid JSON with these keys:
    {{
        "source_category": "category",
        "confidence": "high/medium/low",
        "reason": "brief explanation"
    }}
    """

    response = client.chat.completions.create(
        model="openai/gpt-oss-20b",
        messages=[
            {"role": "user", "content": prompt}
        ],
        temperature=0
    )

    content = response.choices[0].message.content.strip()
    content = content.removeprefix("```json").removesuffix("```").strip()
    
    result = json.loads(content)

    # return the full dictionary
    return result

    
df_ww = pd.read_csv(f"{output_dir}/wastewater_samples.csv")
df_samples_cluster_with_WW_samples = pd.read_csv(f"{output_dir}/wastewater_close_samples.csv")

df_search_sources = pd.concat([df_ww[['target_acc', 'isolation_source', 'source_type', 'epi_type']], # in this dataframe, target_acc is the WW sample
                               df_samples_cluster_with_WW_samples[['target_acc', 'isolation_source', 'source_type', 'epi_type']] # in this dataframe, target_acc is the sample that clusters with the WW sample in the previous df
                              ]).drop_duplicates(subset='target_acc').reset_index(drop=True)

if os.path.isfile(output_file):
    df_finished_sources = pd.read_csv(output_file)
    df_search_sources = df_search_sources.query("target_acc not in @df_finished_sources.target_acc")

if len(df_search_sources) > 0:

    # these are easy rule-based classifiers, so do that to save time and API usage
    df_search_sources.loc[df_search_sources['isolation_source'].str.contains('wastewater', case=False), 'source_category'] = 'wastewater'
    
    for col in ['isolation_source', 'source_type', 'epi_type']:
        df_search_sources.loc[df_search_sources[col].str.contains('human|clinical', case=False), 'source_category'] = 'clinical'
    
    df_search_sources.loc[(df_search_sources['isolation_source']=='food') | (df_search_sources['source_type']=='food'), 'source_category'] = 'food'
    
    print(len(df_search_sources.loc[pd.isnull(df_search_sources['source_category'])]))
    
    for i, row in df_search_sources.loc[pd.isnull(df_search_sources['source_category'])].iterrows():
    
        result = classify_source(row['isolation_source'], row['source_type'], row['epi_type'])
    
        # add to dataframe
        df_search_sources.loc[i, ['source_category', 'confidence', 'reason']] = [result['source_category'], result['confidence'], result['reason']]
    
    # save dataframe
    df_search_sources.to_csv(f"{output_dir}/sample_sources.csv", index=False)