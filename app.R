library(shiny)
library(dplyr)
library(readr)
library(DT)
library(ggplot2)

# Load cleaned master marker table once at startup
markers_master <- readRDS("data/markers_master.rds")

ui <- fluidPage(
  titlePanel("Human Cortex Marker Checker (v1)"),
  sidebarLayout(
    sidebarPanel(
      textAreaInput(
        "gene_input",
        "Paste HGNC Gene Symbols (one per line, comma-, or space-separated):",
        rows = 10,
        placeholder = "AQP4\nGFAP\nSLC1A3\nCLDN5\nFLT1\nTMEM119\nP2RY12\nMBP\nMOG\nPDGFRA"
      ),
      radioButtons(
        "tier_choice",
        "Marker Stringency Tier:",
        choices = c(
          "Stringent (top 100/source)" = "stringent",
          "Lenient (top 500/source)"   = "lenient"
        ),
        selected = "stringent"
      ),
      selectInput(
        "min_agree",
        "Minimum Source Agreement:",
        choices = c(
          "Any (≥ 1 source)"              = 1,
          "Consensus (≥ 2 sources)"       = 2,
          "High Confidence (≥ 3 sources)" = 3
        ),
        selected = 1
      ),
      numericInput(
        "bg_size",
        "Background Gene Universe Size:",
        value = 20000,
        min = 1000,
        max = 50000,
        step = 1000
      ),
      actionButton("run_btn", "Run Enrichment Check", class = "btn-primary"),
      hr(),
      helpText(
        "References: BRETIGEA, Mathys et al. (2019), Human Protein Atlas (single-nuclei brain), ",
        "and Allen Institute Human Cortex SMART-seq. ",
        "Max possible sources: 4 for glia (astrocyte, microglia, oligodendrocyte, opc); ",
        "3 for endothelial, excitatory_neuron, and inhibitory_neuron; 1 for neuron_pooled."
      )
    ),
    mainPanel(
      tabsetPanel(
        tabPanel(
          "Enrichment Summary",
          br(),
          plotOutput("enrich_plot", height = "320px"),
          br(),
          downloadButton("dl_summary", "Download Summary CSV"),
          br(), br(),
          DTOutput("summary_table")
        ),
        tabPanel(
          "Matched Genes Detail",
          br(),
          downloadButton("dl_matches", "Download Matched Genes CSV"),
          br(), br(),
          DTOutput("matches_table")
        )
      )
    )
  )
)

server <- function(input, output, session) {
  
  # Parse user gene list cleanly
  parsed_genes <- eventReactive(input$run_btn, {
    raw <- input$gene_input
    req(nzchar(trimws(raw)))
    tokens <- unlist(strsplit(raw, "[,;[:space:]]+"))
    unique(toupper(trimws(tokens[nzchar(tokens)])))
  })
  
  # Filter master table to selected tier & minimum agreement
  active_refs <- eventReactive(input$run_btn, {
    min_a <- as.integer(input$min_agree)
    markers_master |>
      filter(tier == input$tier_choice, n_sources_agree >= min_a) |>
      distinct(gene, cell_type, n_sources_agree, max_possible_sources, sources_list) |>
      mutate(agreement_ratio = paste0(n_sources_agree, "/", max_possible_sources))
  })
  
  # Run one-sided Fisher's exact test per cell type (enriched output table)
  enrichment_res <- eventReactive(input$run_btn, {
    q_genes <- parsed_genes()
    refs    <- active_refs()
    n_query <- length(q_genes)
    N       <- max(as.integer(input$bg_size), n_query + 1)
    
    cell_types <- sort(unique(refs$cell_type))
    
    res_list <- lapply(cell_types, function(ct) {
      ct_df    <- refs |> filter(cell_type == ct)
      ct_genes <- ct_df$gene
      max_src  <- unique(ct_df$max_possible_sources)[1]
      overlap  <- intersect(q_genes, ct_genes)
      
      a     <- length(overlap)
      b     <- length(ct_genes) - a
      c_val <- n_query - a
      d     <- max(0, N - (a + b + c_val))
      
      ft <- fisher.test(matrix(c(a, b, c_val, d), nrow = 2), alternative = "greater")
      expected <- (n_query * length(ct_genes)) / N
      
      tibble(
        cell_type         = ct,
        max_sources       = max_src,
        overlap_count     = a,
        expected          = round(expected, 2),
        pct_input         = round((a / n_query) * 100, 1),
        marker_set_size   = length(ct_genes),
        odds_ratio        = round(unname(ft$estimate), 2),
        p_value           = signif(ft$p.value, 3),
        overlapping_genes = paste(sort(overlap), collapse = ", ")
      )
    })
    
    bind_rows(res_list) |>
      mutate(
        padj   = signif(p.adjust(p_value, method = "BH"), 3),
        status = ifelse(padj < 0.05, "Significant", "Not significant")
      ) |>
      relocate(padj, status, .after = p_value) |>
      arrange(padj, desc(overlap_count))
  })
  
  # Formatted DT table for Enrichment Summary
  output$summary_table <- renderDT({
    req(enrichment_res())
    
    display_df <- enrichment_res() |>
      mutate(
        cell_type = gsub("_", " ", tools::toTitleCase(cell_type)),
        pct_input = paste0(pct_input, "%")
      )
    
    datatable(
      display_df,
      rownames = FALSE,
      colnames = c(
        "Cell Type"         = "cell_type",
        "Max Sources"       = "max_sources",
        "Overlap"           = "overlap_count",
        "Expected"          = "expected",
        "% of Input"        = "pct_input",
        "Marker Set Size"   = "marker_set_size",
        "Odds Ratio"        = "odds_ratio",
        "p-value"           = "p_value",
        "FDR (padj)"        = "padj",
        "Status"            = "status",
        "Overlapping Genes" = "overlapping_genes"
      ),
      options = list(
        pageLength = 10,
        scrollX    = TRUE,
        dom        = "ftip"
      )
    ) |>
      formatStyle(
        "Status",
        target = "row",
        backgroundColor = styleEqual(
          c("Significant", "Not significant"),
          c("#ebf4ff", "#ffffff")
        )
      ) |>
      formatStyle(
        "Status",
        color = styleEqual(
          c("Significant", "Not significant"),
          c("#1a365d", "#718096")
        ),
        fontWeight = styleEqual(
          c("Significant", "Not significant"),
          c("bold", "normal")
        )
      ) |>
      formatSignif(c("p-value", "FDR (padj)"), digits = 3)
  })
 
   # Enrichment bar plot (-log10 padj)
  output$enrich_plot <- renderPlot({
    df <- enrichment_res() |>
      mutate(
        neg_log10_padj = -log10(pmax(padj, 1e-300)),
        sig            = padj < 0.05,
        label          = paste0("n=", overlap_count)
      )
    
    ggplot(df, aes(x = reorder(cell_type, neg_log10_padj), y = neg_log10_padj, fill = sig)) +
      geom_col(width = 0.7) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
      geom_text(aes(label = label), hjust = -0.15, size = 3.6) +
      coord_flip() +
      scale_fill_manual(
        values = c("TRUE" = "#2b6cb0", "FALSE" = "#cbd5e0"),
        labels = c("TRUE" = "padj < 0.05", "FALSE" = "Not significant"),
        name   = NULL
      ) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
      labs(
        title    = "Cell-Type Enrichment (-log10 adjusted p-value)",
        subtitle = "Dashed line marks FDR = 0.05 (Benjamini-Hochberg)",
        x        = NULL,
        y        = expression(-log[10](p[adj]))
      ) +
      theme_minimal(base_size = 13) +
      theme(
        legend.position = "bottom",
        panel.grid.minor = element_blank()
      )
  })
  
  # Matched gene-level detail table
  matched_detail <- eventReactive(input$run_btn, {
    q_genes <- parsed_genes()
    active_refs() |>
      filter(gene %in% q_genes) |>
      select(gene, cell_type, agreement = agreement_ratio, sources_list) |>
      arrange(cell_type, desc(agreement), gene)
  })
  
  output$matches_table <- renderDT({
    req(matched_detail())
    datatable(matched_detail(), options = list(pageLength = 15, scrollX = TRUE), rownames = FALSE)
  })
  
  output$dl_summary <- downloadHandler(
    filename = function() paste0("cortex_marker_enrichment_", input$tier_choice, ".csv"),
    content  = function(file) write_csv(enrichment_res(), file)
  )
  
  output$dl_matches <- downloadHandler(
    filename = function() paste0("cortex_marker_matches_", input$tier_choice, ".csv"),
    content  = function(file) write_csv(matched_detail(), file)
  )
}

shinyApp(ui = ui, server = server)