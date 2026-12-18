from pathlib import Path

import pandas as pd
import plotly.express as px
import networkx as nx
import plotly.graph_objects as go
from shiny import App, reactive, render, ui
from shinywidgets import output_widget, render_widget


# Place both CSV files in dashboard/data/.
DATA_DIR = Path(__file__).parent / "data"
WW_FILE = f"{DATA_DIR}/wastewater_samples.csv"
SOURCES_FILE = f"{DATA_DIR}/sample_sources.csv"
CLOSE_FILE = f"{DATA_DIR}/wastewater_close_samples.csv"

ww = pd.read_csv(WW_FILE, dtype={"target_acc": "string"})

sample_sources = pd.read_csv(SOURCES_FILE)

close = pd.read_csv(
    CLOSE_FILE,
    dtype={"WW_sample": "string", "target_acc": "string", "Cluster": "string"},
)

# add sample sources to both files
ww = ww.merge(sample_sources, on='target_acc').rename(columns={'target_acc': 'Close_sample'})
close = close.merge(sample_sources, on='target_acc').rename(columns={'target_acc': 'Close_sample', 'source_category': 'Sample Source', 'SNP_cluster': 'Cluster'})

# Parse dates once, before the app starts.
ww["collection_date"] = pd.to_datetime(ww["collection_date"], errors="coerce")
close["collection_date"] = pd.to_datetime(close["collection_date"], errors="coerce")

# These fields are expected to be added by the upstream cleaning pipeline.
# Keeping the app tolerant of missing columns makes it usable in the meantime.
for column in ["Sample Source", "Lineage", "CC", "ST"]:
    if column not in close.columns:
        close[column] = pd.NA

# Join wastewater metadata onto each wastewater–close-isolate pair.
ww_metadata = ww.rename(
    columns={column: f"ww_{column}" for column in ww.columns}
)
pairs = close.merge(
    ww_metadata,
    left_on="WW_sample",
    right_on="ww_Close_sample",
    how="left",
    validate="many_to_one",
)

pairs["close_year"] = pairs["collection_date"].dt.year.astype("Int64").astype("string")
pairs["ww_year"] = pairs["ww_collection_date"].dt.year.astype("Int64").astype("string")
pairs["Sample Source"] = pairs["Sample Source"].fillna("Unclassified")
pairs["Cluster"] = pairs["Cluster"].fillna("Unknown")


def choices_for(column):
    values = sorted(
        pairs[column].dropna().astype(str).unique().tolist(),
        key=str.casefold,
    )
    return {"All": "All", **{value: value for value in values}}


max_snp = max(1, int(pairs["SNP_dist"].max())) if not pairs.empty else 10
default_snp = min(20, max_snp)

app_ui = ui.page_sidebar(
    ui.sidebar(
        ui.h4("Filters"),
        ui.input_select("ww_sample", "Wastewater sample", choices_for("WW_sample")),
        ui.input_checkbox("normalize", "Normalize to Percent", value=False),
        ui.input_slider(
            "max_snp",
            "Maximum pairwise SNP distance",
            min=0,
            max=max_snp,
            value=default_snp,
            step=1,
        ),
        ui.hr(),
        ui.p("Filters apply to the close-isolate records and their associated wastewater samples."),
        width=300,
    ),
    ui.navset_tab(
        ui.nav_panel(
            "Overview",
            ui.layout_columns(
                ui.value_box("Wastewater isolates represented", ui.output_text("n_ww"), showcase=None),
                ui.value_box("Close Isolates", ui.output_text("n_close"), showcase=None),
                col_widths=(6, 6),
            ),
            ui.layout_columns(
                ui.card(ui.card_header("Pairwise SNP-distance distribution"), output_widget("snp_hist")),
                ui.card(ui.card_header("Close isolates by source category"), output_widget("source_overview")),
                col_widths=(6, 6),
            ),
            ui.card(ui.card_header("Number of unique close isolates by NCBI cluster"), output_widget("cluster_overview")),
        ),
        ui.nav_panel(
            "Source characterization",
            ui.layout_columns(
                ui.card(ui.card_header("Unique close isolates by source category"), output_widget("source_bar")),
                ui.card(ui.card_header("Source category by lineage"), output_widget("source_lineage")),
                col_widths=(6, 6),
            ),
            ui.layout_columns(
                ui.card(ui.card_header("Close-isolate SNP distances by source category"), output_widget("source_snp")),
                ui.card(ui.card_header("Lineage distribution"), output_widget("lineage_bar")),
                col_widths=(6, 6),
            ),
            ui.layout_columns(
                ui.card(ui.card_header("Clonal complex distribution"), output_widget("cc_bar")),
                ui.card(ui.card_header("Sequence type distribution"), output_widget("st_bar")),
                col_widths=(6, 6),
            ),
        ),
        ui.nav_panel(
            "Temporal analysis",
            ui.layout_columns(
                ui.card(ui.card_header("Unique close isolates by collection year"), output_widget("close_year_plot")),
                ui.card(ui.card_header("Wastewater isolates by collection year"), output_widget("ww_year_plot")),
                col_widths=(6, 6),
            ),
            ui.layout_columns(
                ui.card(ui.card_header("Source category over time"), output_widget("source_time")),
                ui.card(ui.card_header("SNP distance by close-isolate collection year"), output_widget("snp_time")),
                col_widths=(6, 6),
            ),
            ui.card(
                ui.card_header("Time between close-isolate and wastewater-isolate collection"),
                output_widget("date_difference"),
            ),
        ),
        ui.nav_panel(
            "Explore isolates",
            ui.layout_columns(
                # ui.card(ui.card_header("Unique close isolates by cluster"), output_widget("cluster_detail")),
                # ui.card(ui.card_header("SNP distances within selected records"), output_widget("cluster_snp")),
                ui.card(ui.card_header("Minimum spanning tree"), output_widget("mst_plot")),
                col_widths=(12,),
            ),
            ui.card(
                ui.card_header("Close-isolate records"),
                ui.output_data_frame("records"),
            ),
            ui.download_button("download", "Download filtered pairwise records"),
        ),
    ),
    title="NY Listeria wastewater relatedness",
)


def unique_isolates(data, column="Close_sample"):
    return data.drop_duplicates(column)


def top_categories(data, column, n=20):
    result = (
        unique_isolates(data)[column]
        .fillna("Unknown")
        .astype(str)
        .value_counts()
        .head(n)
        .rename_axis(column)
        .reset_index(name="# of Close Isolates")
    )
    return result


def make_empty_plot(message="No records match the selected filters."):
    fig = px.scatter(title=message)
    fig.update_xaxes(visible=False)
    fig.update_yaxes(visible=False)
    return fig


def plot_bar(data, x, y, title, orientation="v", normalize=False):
    if data.empty:
        return make_empty_plot()

    d = data.groupby(x, dropna=False)[y].sum().reset_index()

    if normalize:
        d[y] = d[y] / d[y].sum() * 100
        if orientation == "h":
            fig = px.bar(d, x=y, y=["All samples"] * len(d), color=x,
                         orientation="h", title=title)
        else:
            fig = px.bar(d, x=["All samples"] * len(d), y=y, color=x,
                         title=title)
        fig.update_layout(barmode="stack")
    elif orientation == "h":
        fig = px.bar(d, x=y, y=x, orientation="h", title=title)
    else:
        fig = px.bar(d, x=x, y=y, title=title)

    fig.update_layout(margin=dict(l=20, r=20, t=50, b=30))

    if orientation == "v":
        fig.update_layout(yaxis_title="Percent" if normalize else "Count",
                          xaxis_title=None if normalize else x)
    else:
        fig.update_layout(xaxis_title="Percent" if normalize else "Count",
                          yaxis_title=None if normalize else x)

    return fig


def plot_mst(d):
    d = d.dropna(subset=["WW_sample", "Close_sample", "SNP_dist", "Sample Source"]).copy()
    if d.empty:
        return make_empty_plot()

    d["SNP_dist"] = pd.to_numeric(d["SNP_dist"], errors="coerce")
    d = d.dropna(subset=["SNP_dist"])
    if d.empty:
        return make_empty_plot()

    d = d.groupby(["WW_sample", "Close_sample"], as_index=False).agg({
                    "SNP_dist": "min",
                    "Sample Source": "first"
                })
    
    G = nx.from_pandas_edgelist(
        d, source="WW_sample", target="Close_sample", edge_attr="SNP_dist"
    )
    if G.number_of_edges() == 0:
        return make_empty_plot()

    mst = nx.minimum_spanning_tree(G, weight="SNP_dist")

    # mst_inv = mst.copy()
    # for u, v, data in mst_inv.edges(data=True):
    #     data["inv_weight"] = 10 + 1 - data["SNP_dist"]
    
    # pos = nx.spring_layout(mst_inv, seed=42, weight="inv_weight")
    pos = nx.spring_layout(mst, seed=42, weight=None)
    
    edge_x, edge_y = [], []
    for u, v in mst.edges():
        x0, y0 = pos[u]
        x1, y1 = pos[v]
        edge_x.extend([x0, x1, None])
        edge_y.extend([y0, y1, None])

    edge_trace = go.Scatter(
        x=edge_x, y=edge_y, mode="lines",
        line=dict(width=1, color="gray"),
        hoverinfo="none", showlegend=False,
    )
    edge_labels = go.Scatter(
        x=[(pos[u][0] + pos[v][0]) / 2 for u, v in mst.edges()],
        y=[(pos[u][1] + pos[v][1]) / 2 for u, v in mst.edges()],
        mode="text",
        text=[str(mst[u][v]["SNP_dist"]) for u, v in mst.edges()],
        textfont=dict(size=10),
        hoverinfo="none", showlegend=False,
    )

    ww_samples = set(d["WW_sample"].astype(str))
    close_samples = set(d["Close_sample"].astype(str))
    ww_nodes = [n for n in mst.nodes if str(n) in ww_samples and str(n) not in close_samples]
    close_nodes = [n for n in mst.nodes if str(n) in close_samples and str(n) not in ww_samples]
    both_nodes = [n for n in mst.nodes if str(n) in ww_samples and str(n) in close_samples]

    def node_trace(nodes, name, color, show_dist=False):
        return go.Scatter(
            x=[pos[n][0] for n in nodes],
            y=[pos[n][1] for n in nodes],
            mode="markers+text",
            name=name,
            text=[str(n) for n in nodes],
            textposition="top center",
            marker=dict(size=10, color=color),
            hovertext=[
            f"{n}<br>" + "<br>".join(
                f"SNP distance = {mst[n][neighbor]['SNP_dist']}"
                for neighbor in mst.neighbors(n)
            ) if show_dist else n
            for n in nodes
        ],
            hoverinfo="text",
        )

    fig = go.Figure([
        edge_trace,
        edge_labels,
        node_trace(ww_nodes, "Sample of interest", "black"),
    ])

    source_lookup = (
        d.drop_duplicates("Close_sample")
        .set_index("Close_sample")["Sample Source"]
        .to_dict()
    )

    sources = sorted(d["Sample Source"].dropna().unique())
    color_map = dict(zip(sources, px.colors.qualitative.Plotly))

    for source in sources:
        nodes = [n for n in close_nodes if source_lookup.get(n) == source]
        if nodes:
            fig.add_trace(
                node_trace(nodes, source, color_map[source], show_dist=True)
            )
    
    # Handle missing Sample Source
    nodes = [n for n in close_nodes if n not in source_lookup or pd.isna(source_lookup[n])]
    if nodes:
        fig.add_trace(
            node_trace(nodes, "Unknown source", "gray", show_dist=True)
        )
    
    fig.update_layout(
        showlegend=True,
        xaxis=dict(visible=False),
        yaxis=dict(visible=False),
        margin=dict(l=20, r=20, t=20, b=20),
    )
    return fig


def current_ww(data):
    return data["WW_sample"].dropna().astype(str).nunique()


def current_close(data):
    return data["Close_sample"].dropna().astype(str).nunique()


def current_clusters(data):
    return data["Cluster"].dropna().astype(str).nunique()


def unique_close_by_year(data):
    return (
        unique_isolates(data)
        .dropna(subset=["collection_date"])
        .assign(year=lambda x: x["collection_date"].dt.year)
        .groupby("year")["Close_sample"]
        .nunique()
        .reset_index(name="# of Close Isolates")
    )


def unique_ww_by_year(data):
    ww_data = data.drop_duplicates("WW_sample")
    return (
        ww_data.dropna(subset=["ww_collection_date"])
        .assign(year=lambda x: x["ww_collection_date"].dt.year)
        .groupby("year")["WW_sample"]
        .nunique()
        .reset_index(name="wastewater_isolates")
    )


# def server(input, output, session):
#     @reactive.Calc
#     def data():
#         d = pairs.copy()

#         selections = {
#             "Cluster": input.cluster(),
#             "Sample Source": input.source(),
#             "Lineage": input.lineage(),
#             "CC": input.cc(),
#             "ST": input.st(),
#             "close_year": input.close_year(),
#         }

#         for column, value in selections.items():
#             if value and value != "All":
#                 d = d[d[column].astype("string") == value]

#         d = d[d["SNP_dist"] <= input.max_snp()]
#         return d

def server(input, output, session):
    @reactive.Calc
    def data():
        d = pairs.copy()
    
        if input.ww_sample() != "All":
            d = d[d["WW_sample"].astype("string") == input.ww_sample()]

        d = d[pd.to_numeric(d["SNP_dist"], errors="coerce") <= input.max_snp()]
        return d

    @output
    @render.text
    def n_ww():
        return f"{current_ww(data()):,}"

    @output
    @render.text
    def n_close():
        return f"{current_close(data()):,}"

    @output
    @render.text
    def n_pairs():
        return f"{len(data()):,}"

    @output
    @render.text
    def n_clusters():
        return f"{current_clusters(data()):,}"

    @output
    @render_widget
    def snp_hist():
        d = data()
        if d.empty:
            return make_empty_plot()
        fig = px.histogram(
            d,
            x="SNP_dist",
            nbins=min(30, max(1, d["SNP_dist"].nunique())),
            title=None,
            labels={"SNP_dist": "Pairwise SNP distance", "count": "Number of pairs"},
        )
        fig.update_layout(margin=dict(l=20, r=20, t=20, b=35))
        return fig

    @output
    @render_widget
    def source_overview():
        d = top_categories(data(), "Sample Source")
        return plot_bar(d, "Sample Source", "# of Close Isolates", None, "h", normalize=input.normalize())

    @output
    @render_widget
    def cluster_overview():
        d = data().groupby("Cluster")["Close_sample"].nunique().reset_index(name="# of Close Isolates")
        d = d.sort_values("# of Close Isolates", ascending=False)
        return plot_bar(d, "Cluster", "# of Close Isolates", None, "h", normalize=input.normalize())

    @output
    @render_widget
    def source_bar():
        d = top_categories(data(), "Sample Source")
        return plot_bar(d, "Sample Source", "# of Close Isolates", None, "h", normalize=input.normalize())

    @output
    @render_widget
    def source_lineage():
        d = unique_isolates(data())
        d = d.groupby(["Lineage", "Sample Source"])["Close_sample"].nunique().reset_index(name="n")
        d = d[d["Lineage"].notna()]
    
        if d.empty:
            return make_empty_plot("Lineage data not available.")
    
        if input.normalize():
            d["n"] = d["n"] / d.groupby("Lineage")["n"].transform("sum") * 100
    
        fig = px.bar(d, x="Lineage", y="n", color="Sample Source", barmode="stack")
        fig.update_layout(yaxis_title="Percent" if input.normalize() else "Count")
    
        return fig

    @output
    @render_widget
    def source_snp():
        d = data()
        if d.empty:
            return make_empty_plot()
        return px.box(d, x="Sample Source", y="SNP_dist", points="outliers")

    @output
    @render_widget
    def lineage_bar():
        d = top_categories(data(), "Lineage")
        if d["Lineage"].astype(str).eq("<NA>").all():
            return make_empty_plot("Lineage data not available.")
        return plot_bar(d, "Lineage", "# of Close Isolates", None, "h", normalize=input.normalize())

    @output
    @render_widget
    def cc_bar():
        d = top_categories(data(), "CC")
        if d["CC"].astype(str).eq("<NA>").all():
            return make_empty_plot("CC data not available.")
        return plot_bar(d, "CC", "# of Close Isolates", None, "h", normalize=input.normalize())

    @output
    @render_widget
    def st_bar():
        d = top_categories(data(), "ST")
        if d["ST"].astype(str).eq("<NA>").all():
            return make_empty_plot("ST data not available.")
        return plot_bar(d, "ST", "# of Close Isolates", None, "h", normalize=input.normalize())

    @output
    @render_widget
    def close_year_plot():
        d = unique_close_by_year(data())
        if d.empty:
            return make_empty_plot("Close-isolate collection dates unavailable.")
        return px.bar(d, x="year", y="# of Close Isolates")

    @output
    @render_widget
    def ww_year_plot():
        d = unique_ww_by_year(data())
        if d.empty:
            return make_empty_plot("Wastewater collection dates unavailable.")
        return px.bar(d, x="year", y="wastewater_isolates")

    @output
    @render_widget
    def source_time():
        d = unique_isolates(data()).dropna(subset=["collection_date"]).copy()
        if d.empty:
            return make_empty_plot("Close-isolate collection dates unavailable.")
        d["year"] = d["collection_date"].dt.year
        d = d.groupby(["year", "Sample Source"])["Close_sample"].nunique().reset_index(name="n")
        return px.bar(d, x="year", y="n", color="Sample Source", barmode="stack")

    @output
    @render_widget
    def snp_time():
        d = data().dropna(subset=["collection_date"])
        if d.empty:
            return make_empty_plot("Close-isolate collection dates unavailable.")
        d = d.copy()
        d["collection_year"] = d["collection_date"].dt.year
        return px.box(d, x="collection_year", y="SNP_dist", points="outliers")

    @output
    @render_widget
    def date_difference():
        d = data().dropna(subset=["collection_date", "ww_collection_date"]).copy()
        if d.empty:
            return make_empty_plot("Both collection dates are needed.")
        d["days_between"] = (d["collection_date"] - d["ww_collection_date"]).dt.days
        return px.histogram(
            d,
            x="days_between",
            labels={"days_between": "Close-isolate date minus wastewater date (days)"},
        )


    @output
    @render_widget
    def mst_plot():
        return plot_mst(data())

    @output
    @render.data_frame
    def records():
        columns = [
            "Cluster", "WW_sample", "ww_collection_date", "Lineage", "CC", "ST", "SNP_dist", "Close_sample",
            "Sample Source",
            "collection_date", "isolation_source", "source_type",
            "epi_type", "geo_loc_name", "PulseNet",
        ]
        columns = [column for column in columns if column in data().columns]
    
        d = data()[columns].copy()
    
        for col in ["ww_collection_date", "collection_date"]:
            if col in d.columns:
                d[col] = d[col].dt.strftime("%Y-%m-%d")
    
        return render.DataGrid(d, filters=True, selection_mode="rows")
        
    @output
    @render.download_button(filename="wastewater_close_samples_filtered.csv")
    def download():
        yield data().to_csv(index=False)

app = App(app_ui, server)
