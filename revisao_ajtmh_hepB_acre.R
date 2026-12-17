# =================================================================
# AJTMH-26-0294 | Revisão
# Tabela 1, mapa por município e série histórica com cobertura vacinal
# Hepatite B (HBV) e coinfecção B+D (HBV+HDV)
# Residentes no Acre, confirmação laboratorial, SINAN, 2007-2022
#
# Saídas (pasta "saida"):
#   fluxo_selecao.csv           números para o Método (fluxo STROBE)
#   completude_variaveis.csv    % ignorado/em branco (Limitações)
#   casos_analiticos.csv        base final usada em tudo
#   Tabela1_HBV_HDV_Acre.docx
#   taxas_municipio.csv + Figura_mapa_taxa_municipio.(tiff|png)
#   serie_casos_cobertura.csv + Figura_serie_casos_cobertura.(tiff|png)
#   testagem_antiHDV_ano.csv    % de casos testados para anti-HDV por ano
#   idade_coorte_periodo.csv    idade mediana e nascidos >= 2000, por período
#   sessionInfo.txt             versões do R e dos pacotes
#
# Rode etapa por etapa (selecione e Ctrl+Enter).
# =================================================================


# ---- ETAPA 0. Pacotes e parâmetros ------------------------------

pacotes <- c("tidyverse", "sf", "geobr", "flextable",
             "officer", "patchwork", "remotes", "sidrar", "spdep", "ggspatial")
novos <- pacotes[!pacotes %in% installed.packages()[, "Package"]]
if (length(novos)) install.packages(novos)

if (!requireNamespace("read.dbc", quietly = TRUE)) {
  try(install.packages("read.dbc"), silent = TRUE)
  if (!requireNamespace("read.dbc", quietly = TRUE)) {
    remotes::install_github("danicat/read.dbc")
  }
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(geobr)
  library(flextable)
  library(officer)
  library(patchwork)
  library(read.dbc)
  library(sidrar)
  library(spdep)
  library(ggspatial)
})

# Período: 2007-2022 (Sinan NET), definido com o prof. Wildo
anos <- 2007:2022

# Pastas: tudo fica dentro do diretório de trabalho atual.
# Confira com getwd(); o .rds já baixado está em dados_sinan/ dessa pasta.
pasta_dados <- "dados_sinan"
pasta_saida <- "saida"
dir.create(pasta_dados, showWarnings = FALSE)
dir.create(pasta_saida, showWarnings = FALSE)
options(timeout = 900)

# Critérios de seleção
COD_LAB <- 1               # CLASSI_FIN: 1 = confirmação laboratorial
COD_SIM <- 1               # HBV, HDV, HCV: 1 = vírus presente
EXCLUIR_HCV <- FALSE       # TRUE exclui coinfecção B+C do grupo HBV
INCLUIR_HDV_SEM_HBV <- TRUE  # HDV marcado e HBV em branco entra como HBV+HDV
REMOVER_DUPLICADOS <- TRUE # remove registros idênticos em todas as colunas

# Tabela 1: escolaridade só entre adultos (crianças ainda não concluíram o ensino)
IDADE_MIN_ESCOLARIDADE <- 18

# Funções auxiliares
num <- function(x) suppressWarnings(as.integer(x))

idade_anos <- function(x) {
  u <- substr(x, 1, 1)
  n <- suppressWarnings(as.numeric(substr(x, 2, 4)))
  idade <- case_when(u == "4" ~ n,
                     u %in% c("1", "2", "3") ~ 0,
                     TRUE ~ NA_real_)
  if_else(idade > 110, NA_real_, idade)
}

rotular <- function(x, mapa, ign = "Unknown") {
  x <- as.character(num(x))
  factor(coalesce(unname(mapa[x]), ign), levels = unique(c(mapa, ign)))
}

# Guarda o número de registros em cada passo da seleção
fluxo <- tibble(passo = character(), n = integer())
registrar <- function(df, passo) {
  fluxo <<- add_row(fluxo, passo = passo, n = nrow(df))
  message(sprintf("%-60s %7d", passo, nrow(df)))
  invisible(df)
}


# ---- ETAPA 1. Download do SINAN e filtro de residência no Acre ----

baixar_hepa <- function(ano) {
  aa  <- sprintf("%02d", ano %% 100)
  arq <- file.path(pasta_dados, paste0("HEPABR", aa, ".dbc"))

  if (!file.exists(arq)) {
    base <- "ftp://ftp.datasus.gov.br/dissemin/publicos/SINAN/DADOS/"
    ok <- FALSE
    for (sub in c("FINAIS/", "PRELIM/")) {
      url <- paste0(base, sub, "HEPABR", aa, ".dbc")
      ok <- tryCatch({
        download.file(url, arq, mode = "wb", quiet = TRUE)
        TRUE
      }, error = function(e) FALSE, warning = function(w) FALSE)
      if (ok) break
    }
    if (!ok) {
      if (file.exists(arq)) file.remove(arq)
      warning("Arquivo não encontrado para ", ano)
      return(NULL)
    }
  }

  message("Lendo ", ano)
  read.dbc(arq) |>
    mutate(across(everything(), as.character)) |>
    # SG_UF = UF de residência; ID_MN_RESI = município de residência
    filter(SG_UF == "12" | str_starts(ID_MN_RESI, "12")) |>
    mutate(ANO_ARQ = ano)
}

# Se o .rds já existe, lê direto e não baixa de novo
arq_rds <- file.path(pasta_dados, "hepa_acre_bruto.rds")
if (file.exists(arq_rds)) {
  hep_ac <- readRDS(arq_rds)
} else {
  hep_ac <- map(anos, baixar_hepa) |> compact() |> bind_rows()
  saveRDS(hep_ac, arq_rds)
}
hep_ac <- as_tibble(hep_ac)

# Checagem: todos os anos presentes
anos_faltando <- setdiff(anos, unique(hep_ac$ANO_ARQ))
if (length(anos_faltando)) warning("Anos sem dados: ", paste(anos_faltando, collapse = ", "))

registrar(hep_ac, "1. Notificações de hepatites virais, residentes no Acre")

# Conferência dos códigos (já validada; mantida para rastreabilidade)
for (v in c("CLASSI_FIN", "HBV", "HDV", "HCV", "FORMA", "FONTE", "HEPATITB", "HIV")) {
  cat("\n=====", v, "=====\n")
  print(table(hep_ac[[v]], ANO = hep_ac$ANO_ARQ, useNA = "ifany"))
}
cat("\n===== HBV x HDV x HCV =====\n")
print(as_tibble(count(hep_ac, HBV, HDV, HCV)), n = Inf)


# ---- ETAPA 2. Seleção dos casos -----------------------------------

if (REMOVER_DUPLICADOS) {
  hep_ac <- hep_ac |> distinct(across(-ANO_ARQ), .keep_all = TRUE)
}
registrar(hep_ac, "2. Após remover registros duplicados idênticos")

base <- hep_ac |>
  mutate(classi = num(CLASSI_FIN),
         b = num(HBV) %in% COD_SIM,
         d = num(HDV) %in% COD_SIM,
         c = num(HCV) %in% COD_SIM,
         ano = coalesce(num(NU_ANO), ANO_ARQ)) |>
  filter(ano %in% anos)

base <- base |> filter(b | (INCLUIR_HDV_SEM_HBV & d)) |>
  registrar("3. Com marcação de vírus B (ou D)")

base <- base |> filter(classi == COD_LAB) |>
  registrar("4. Com confirmação laboratorial")

if (EXCLUIR_HCV) {
  base <- base |> filter(!c) |> registrar("5. Excluída coinfecção B+C")
}

casos <- base |>
  mutate(
    tipo = factor(if_else(d, "HBV+HDV", "HBV"), levels = c("HBV", "HBV+HDV")),
    cod6 = substr(ID_MN_RESI, 1, 6)
  )

fluxo <- bind_rows(
  fluxo,
  count(casos, tipo) |> transmute(passo = paste0("   ", tipo), n),
  tibble(passo = c("   HDV marcado sem HBV (incluídos em HBV+HDV)",
                   "   HBV com coinfecção HCV"),
         n = c(sum(casos$d & !casos$b), sum(casos$c)))
)
print(fluxo, n = Inf)
write_excel_csv(fluxo, file.path(pasta_saida, "fluxo_selecao.csv"))

# Casos por ano e tipo
count(casos, ano, tipo) |>
  complete(ano = anos, tipo, fill = list(n = 0)) |>
  pivot_wider(names_from = tipo, values_from = n) |>
  print(n = Inf)

# Completude das variáveis da Tabela 1 (% em branco ou ignorado)
# Ignorado = 9 ou 99 (inclui "09"); sexo ignorado = "I".
# Em FONTE, "09" é tratamento dentário: lá só "99" é ignorado.
ignorado <- function(x, so_99 = FALSE) {
  x <- str_trim(x)
  cod_ign <- if (so_99) 99L else c(9L, 99L)
  is.na(x) | x == "" | x == "I" | num(x) %in% cod_ign
}
completude <- casos |>
  select(tipo, NU_IDADE_N, CS_SEXO, CS_RACA, CS_ESCOL_N, HIV, CS_GESTANT,
         FORMA, FONTE, HEPATITB, ID_MN_RESI) |>
  mutate(across(-c(tipo, FONTE), ignorado),
         FONTE = ignorado(FONTE, so_99 = TRUE)) |>
  group_by(tipo) |>
  summarise(across(everything(), ~ round(100 * mean(.x), 1)), n = n()) |>
  pivot_longer(-c(tipo, n), names_to = "variavel", values_to = "pct_ign_branco") |>
  pivot_wider(names_from = tipo, values_from = c(n, pct_ign_branco))
print(completude, n = Inf)
write_excel_csv(completude, file.path(pasta_saida, "completude_variaveis.csv"))

# Testagem anti-HDV por ano (ANTIHDV: 1 reagente, 2 não reagente,
# 3 inconclusivo, 4 não realizado). Sustenta a discussão da queda do HBV+HDV.
testagem_hdv <- casos |>
  group_by(ano) |>
  summarise(casos_hbv  = n(),
            testados   = sum(ANTIHDV %in% c("1", "2")),
            reagentes  = sum(ANTIHDV %in% "1"),
            .groups = "drop") |>
  mutate(pct_testados = round(100 * testados / casos_hbv, 1),
         pct_reagentes_entre_testados = round(100 * reagentes / pmax(testados, 1), 1))
print(testagem_hdv, n = Inf)
write_excel_csv(testagem_hdv, file.path(pasta_saida, "testagem_antiHDV_ano.csv"))

# Efeito de coorte vacinal: idade mediana por período e nascidos a partir de 2000
coorte <- casos |>
  mutate(idade = idade_anos(NU_IDADE_N),
         nascido_2000_ou_depois = (ano - idade) >= 2000,
         periodo = cut(ano, c(min(anos) - 1, 2012, 2017, max(anos)),
                       labels = c(paste0(min(anos), "-2012"), "2013-2017",
                                  paste0("2018-", max(anos))))) |>
  group_by(tipo, periodo) |>
  summarise(n = n(), idade_mediana = median(idade, na.rm = TRUE),
            p25 = quantile(idade, 0.25, na.rm = TRUE),
            p75 = quantile(idade, 0.75, na.rm = TRUE),
            nascidos_2000_mais = sum(nascido_2000_ou_depois, na.rm = TRUE),
            .groups = "drop")
print(coorte, n = Inf)
write_excel_csv(coorte, file.path(pasta_saida, "idade_coorte_periodo.csv"))

# Base analítica para auditoria
write_excel_csv(casos |> select(-b, -d, -c, -classi),
          file.path(pasta_saida, "casos_analiticos.csv"))


# ---- ETAPA 3. Tabela 1 --------------------------------------------
# Formato pedido pelo prof. Wildo (modelo da tabela de leptospirose):
# colunas Total | HBV | HBV+HDV, cada uma com "No. responses" (registros
# com a variável preenchida) e "No. (%)" (% calculado sobre as respostas).

grupos <- c("Total", "HBV", "HBV+HDV")

td <- casos |>
  mutate(
    idade  = idade_anos(NU_IDADE_N),
    sexo   = CS_SEXO,
    raca   = num(CS_RACA),
    escol  = num(CS_ESCOL_N),
    gest   = num(CS_GESTANT),
    forma  = num(FORMA),
    hiv    = num(HIV),
    vac    = num(HEPATITB),
    fonte  = num(FONTE),
    hcv    = c,
    periodo_cod = case_when(ano <= 2012 ~ 1L, ano <= 2017 ~ 2L, TRUE ~ 3L)
  )

# Divide a base nos três grupos
por_grupo <- list(
  "Total"   = td,
  "HBV"     = filter(td, tipo == "HBV"),
  "HBV+HDV" = filter(td, tipo == "HBV+HDV")
)

fmt_n   <- function(x) formatC(x, format = "d", big.mark = ",")
fmt_pct <- function(n, d) {
  if (d == 0) return("-")
  p <- 100 * n / d
  paste0(fmt_n(n), " (", if (p > 0 & p < 1) "<1" else round(p), ")")
}

# Uma linha: valido() = quem respondeu; tem() = quem tem a característica.
# Se tem = NULL, é linha de cabeçalho de variável categórica (só "No. responses").
linha <- function(rotulo, valido, tem = NULL, nivel = 1, mostra_resp = TRUE) {
  vals <- map(grupos, function(g) {
    d <- por_grupo[[g]]
    v <- valido(d)
    resp <- sum(v, na.rm = TRUE)
    if (is.null(tem)) {
      c(if (mostra_resp) fmt_n(resp) else "-", "-")
    } else {
      n <- sum(v & tem(d), na.rm = TRUE)
      c(if (mostra_resp) fmt_n(resp) else "-", fmt_pct(n, resp))
    }
  })
  tibble(Characteristic = rotulo, nivel = nivel,
         !!!set_names(as.list(unlist(vals)),
                      paste0(rep(grupos, each = 2), c("_resp", "_n"))))
}

secao <- function(rotulo) {
  tibble(Characteristic = rotulo, nivel = 0,
         !!!set_names(as.list(rep("", 6)),
                      paste0(rep(grupos, each = 2), c("_resp", "_n"))))
}

# Categóricas: cabeçalho com respostas + uma linha por categoria
categorica <- function(rotulo, var, mapa) {
  # nomes podem agrupar códigos: "2,3,5" vira c(2, 3, 5)
  codigos <- as.integer(unlist(strsplit(names(mapa), ",")))
  cab <- linha(rotulo, function(d) d[[var]] %in% codigos)
  cats <- imap_dfr(mapa, function(lab, cod) {
    cods <- as.integer(strsplit(cod, ",")[[1]])
    linha(lab, function(d) d[[var]] %in% codigos,
          function(d) d[[var]] %in% cods, nivel = 2, mostra_resp = FALSE)
  })
  bind_rows(cab, cats)
}

faixas_idade <- list(
  "0-14 years"  = c(0, 14),  "15-29 years" = c(15, 29),
  "30-44 years" = c(30, 44), "45-59 years" = c(45, 59),
  "\u226560 years" = c(60, Inf)
)

tab1 <- bind_rows(
  secao("Demographics"),
  linha("Age", function(d) !is.na(d$idade)),
  imap_dfr(faixas_idade, function(lim, lab)
    linha(lab, function(d) !is.na(d$idade),
          function(d) d$idade >= lim[1] & d$idade <= lim[2],
          nivel = 2, mostra_resp = FALSE)),
  linha("Male sex", function(d) d$sexo %in% c("M", "F"), function(d) d$sexo == "M"),
  categorica("Race/skin color", "raca",
             c(`4` = "Brown (pardo)", `1` = "White", `2` = "Black",
               `5` = "Indigenous", `3` = "Asian")),
  linha(paste0("Did not complete elementary school (aged \u2265",
               IDADE_MIN_ESCOLARIDADE, " years)"),
        function(d) d$escol %in% 0:8 & d$idade >= IDADE_MIN_ESCOLARIDADE,
        function(d) d$escol %in% 0:3),
  # CS_GESTANT nesta base: 01 = sim, 02 = não, 06 = não se aplica, 99 = ignorado
  linha("Pregnant (women)", function(d) d$sexo == "F" & d$gest %in% 1:2,
        function(d) d$gest == 1),

  secao("Clinical and epidemiological characteristics"),
  categorica("Clinical form", "forma",
             c(`2` = "Chronic/carrier", `1` = "Acute",
               `3` = "Fulminant", `4` = "Inconclusive")),
  linha("HIV/AIDS coinfection", function(d) d$hiv %in% 1:2, function(d) d$hiv == 1),
  linha("Hepatitis C coinfection", function(d) rep(TRUE, nrow(d)), function(d) d$hcv),
  categorica("Hepatitis B vaccination", "vac",
             c(`1` = "Complete", `2` = "Incomplete", `3` = "Not vaccinated")),
  categorica("Probable source of infection", "fonte",
             c(`1` = "Sexual", `7` = "Household", `4` = "Vertical",
               `10` = "Person to person",
               `2,3,5,6,8,9` = "Percutaneous/parenteral",
               `11` = "Food/water", `12` = "Other")),

  secao("Period of notification"),
  categorica("Period", "periodo_cod",
             set_names(rotulos_periodo_tab <- c(paste0(min(anos), "-2012"),
                                                "2013-2017",
                                                paste0("2018-", max(anos))),
                       c("1", "2", "3")))
)

# Recuo das linhas e cabeçalho em dois níveis
tab1_ft <- tab1 |>
  mutate(Characteristic = case_when(nivel == 2 ~ paste0("    ", Characteristic),
                                    TRUE ~ Characteristic)) |>
  select(-nivel)

ns <- map_int(por_grupo, nrow)
cab1 <- c("Characteristics",
          rep(paste0(grupos, " (N=", fmt_n(ns), ")"), each = 2))
cab2 <- c("", rep(c("No. responses", "No. (%)"), 3))

ft <- flextable(tab1_ft) |>
  delete_part(part = "header") |>
  add_header_row(values = cab2, top = TRUE) |>
  add_header_row(values = cab1, top = TRUE) |>
  merge_h(part = "header", i = 1) |>
  align(j = 2:7, align = "center", part = "all") |>
  align(j = 1, align = "left", part = "all") |>
  bold(i = which(tab1$nivel == 0), j = 1, part = "body") |>
  border_remove() |>
  hline_top(border = officer::fp_border(width = 1), part = "header") |>
  hline(i = 1, j = 2:7, border = officer::fp_border(width = 0.5), part = "header") |>
  hline_bottom(border = officer::fp_border(width = 1), part = "header") |>
  hline_bottom(border = officer::fp_border(width = 1), part = "body") |>
  font(fontname = "Times New Roman", part = "all") |>
  fontsize(size = 9, part = "all") |>
  set_caption(caption = as_paragraph(as_chunk(paste0("Table 1. Characteristics of laboratory-confirmed cases of ",
                     "hepatitis B (HBV) and hepatitis B and D coinfection (HBV+HDV) ",
                     "among residents of Acre, Brazil, ", min(anos), "-", max(anos), "."),
                props = fp_text_default(font.family = "Times New Roman", font.size = 10))),
              fp_p = officer::fp_par(text.align = "left")) |>
  add_footer_lines(paste0(
    "No. responses = records with the variable completed (blank and ",
    "\"unknown\" excluded); percentages use No. responses as denominator. ",
    "Source: SINAN, Brazilian Ministry of Health.")) |>
  fontsize(size = 8, part = "footer") |>
  padding(padding.top = 1, padding.bottom = 1, part = "all") |>
  line_spacing(space = 1, part = "all") |>
  autofit()

ft

save_as_docx(ft, path = file.path(pasta_saida, "Tabela1_HBV_HDV_Acre.docx"),
             pr_section = officer::prop_section(
               page_size = officer::page_size(orient = "landscape")))
write_excel_csv(tab1, file.path(pasta_saida, "Tabela1_HBV_HDV_Acre.csv"))


# ---- ETAPA 4. Mapa: taxa média anual por 100 mil hab., por município ----

# 4.1 Malha municipal do Acre
# Alternativa ao geobr: malha municipal e nomes pela API do IBGE
malha_ibge_acre <- function() {
  url_malha <- paste0("https://servicodados.ibge.gov.br/api/v3/malhas/estados/12",
                      "?formato=application/vnd.geo%2Bjson",
                      "&intrarregiao=municipio&qualidade=intermediaria")
  url_nomes <- "https://servicodados.ibge.gov.br/api/v1/localidades/estados/12/municipios"
  arq_tmp <- tempfile(fileext = ".geojson")
  download.file(url_malha, arq_tmp, mode = "wb", quiet = TRUE)
  malha <- st_read(arq_tmp, quiet = TRUE)
  nomes <- jsonlite::fromJSON(url_nomes)[, c("id", "nome")]
  malha |>
    transmute(code_muni = as.numeric(codarea)) |>
    left_join(tibble(code_muni = as.numeric(nomes$id), name_muni = nomes$nome),
              by = "code_muni")
}

# Baixa uma vez e guarda em cache. O geobr recente falha se for chamado
# duas vezes na mesma sessão do R (erro "dbplyr_tmp ... already exists").
arq_malha <- file.path(pasta_dados, "malha_acre_2020.rds")
if (file.exists(arq_malha)) {
  mun_ac <- readRDS(arq_malha)
} else {
  mun_ac <- tryCatch(
    read_municipality(code_muni = "AC", year = 2020, showProgress = FALSE),
    error = function(e) {
      message("geobr falhou (", conditionMessage(e), ").\n",
              "Baixando a malha direto da API do IBGE.")
      malha_ibge_acre()
    })
  saveRDS(mun_ac, arq_malha)
}
mun_ac <- mun_ac |> mutate(cod6 = substr(as.character(code_muni), 1, 6))
stopifnot(nrow(mun_ac) == 22)

# 4.2 População residente: estimativas do IBGE (SIDRA, tabela 6579)
arq_pop <- file.path(pasta_dados, "pop_acre_sidra6579.rds")
if (file.exists(arq_pop)) {
  pop_raw <- readRDS(arq_pop)
} else {
  pop_raw <- tryCatch(
    get_sidra(x = 6579, variable = 9324,
              period = paste0(min(anos), "-", min(max(anos), 2021)),
              geo = "City", geo.filter = list("State" = 12)),
    error = function(e) stop("Falha no SIDRA: ", conditionMessage(e),
                             "\nTente de novo em alguns minutos."))
  saveRDS(pop_raw, arq_pop)
}

pop_mun <- pop_raw |>
  transmute(cod6 = substr(as.character(`Município (Código)`), 1, 6),
            ano  = as.integer(Ano),
            pop  = as.numeric(Valor)) |>
  group_by(cod6) |>
  summarise(pop_media = mean(pop, na.rm = TRUE),
            anos_pop  = n_distinct(ano), .groups = "drop")

print(pop_mun, n = Inf)
stopifnot(all(mun_ac$cod6 %in% pop_mun$cod6))

# 4.3 Casos por município e tipo, com zeros
sem_mun <- sum(!casos$cod6 %in% mun_ac$cod6)
cat("Casos sem município válido do Acre (fora do mapa):", sem_mun, "\n")

grade <- expand_grid(cod6 = mun_ac$cod6, tipo = levels(casos$tipo)) |>
  left_join(count(casos, cod6, tipo) |> mutate(tipo = as.character(tipo)),
            by = c("cod6", "tipo")) |>
  mutate(n = replace_na(n, 0)) |>
  left_join(pop_mun, by = "cod6") |>
  mutate(pessoa_ano = pop_media * length(anos))

# 4.4 Taxa bruta e taxa suavizada (Bayes empírico global, Poisson).
# A suavização puxa para a média estadual as taxas de municípios pequenos,
# que oscilam muito com poucos casos.
grade <- grade |>
  group_by(tipo) |>
  mutate(
    taxa_bruta = n / pessoa_ano * 1e5,
    taxa_bayes = EBest(n, pessoa_ano, family = "poisson")$estmm * 1e5
  ) |>
  ungroup()

mapa_df <- inner_join(mun_ac, grade, by = "cod6")

mapa_df |>
  st_drop_geometry() |>
  select(cod6, name_muni, tipo, n, pop_media, taxa_bruta, taxa_bayes) |>
  arrange(tipo, desc(taxa_bayes)) |>
  mutate(across(starts_with("taxa"), ~ round(.x, 2))) |>
  write_excel_csv(file.path(pasta_saida, "taxas_municipio.csv"))

fazer_mapa <- function(tp, titulo, escala = FALSE) {
  g <- ggplot(filter(mapa_df, tipo == tp)) +
    geom_sf(aes(fill = taxa_bayes), color = "grey40", linewidth = 0.2) +
    scale_fill_gradient(low = "#fff5eb", high = "#a63603",
                        name = "Rate per\n100,000\ninhabitants/year") +
    labs(title = titulo) +
    theme_void(base_size = 11) +
    theme(legend.position = "right",
          plot.title = element_text(face = "bold", hjust = 0.5))
  if (escala) {
    g <- g +
      annotation_scale(location = "bl", width_hint = 0.25) +
      annotation_north_arrow(location = "tr", height = unit(1, "cm"),
                             width = unit(0.8, "cm"),
                             style = north_arrow_minimal())
  }
  g
}

fig_mapa <- fazer_mapa("HBV", "A. Hepatitis B (HBV)", escala = TRUE) /
            fazer_mapa("HBV+HDV", "B. Hepatitis B+D (HBV+HDV)")

fig_mapa

ggsave(file.path(pasta_saida, "Figura_mapa_taxa_municipio.tiff"), fig_mapa,
       width = 18, height = 20, units = "cm", dpi = 300, compression = "lzw")
ggsave(file.path(pasta_saida, "Figura_mapa_taxa_municipio.png"), fig_mapa,
       width = 18, height = 20, units = "cm", dpi = 300)


# ---- ETAPA 5. Série histórica de casos + cobertura vacinal ---------

# Arquivo cobertura_hepB_acre.csv (separador ;), Acre:
#   ano         ano
#   cob_3doses  cobertura de hepatite B em < 1 ano (TabNet SI-PNI, medida
#               "Hepatite B"; disponível em toda a série 2007-2022)
#   cob_nascer  cobertura da dose ao nascer (Hepatite B até 30 dias);
#               deixe vazio nos anos sem dado
# Se o arquivo não existir, o script cria um modelo vazio para você preencher.
arq_cob <- "cobertura_hepB_acre.csv"
if (!file.exists(arq_cob)) {
  tibble(ano = anos, cob_3doses = NA_real_, cob_nascer = NA_real_) |>
    write_delim(arq_cob, delim = ";", na = "")
  stop("Criei o modelo ", normalizePath(arq_cob),
       ". Preencha as coberturas (ponto como decimal) e rode a ETAPA 5 de novo.")
}

cob <- read_delim(arq_cob, delim = ";",
                  locale = locale(decimal_mark = "."), show_col_types = FALSE) |>
  mutate(across(everything(), as.numeric), ano = as.integer(ano)) |>
  filter(ano %in% anos) |>
  pivot_longer(c(cob_3doses, cob_nascer),
               names_to = "indicador", values_to = "cobertura") |>
  filter(!is.na(cobertura)) |>
  mutate(indicador = recode(indicador,
    cob_3doses = "Hepatitis B vaccine coverage, infants <1 year",
    cob_nascer = "Hepatitis B birth dose coverage (\u226430 days)"))

tem_cob <- nrow(cob) > 0
if (!tem_cob) warning("Cobertura vazia: a figura sai só com os casos. ",
                      "Preencha ", arq_cob, " e rode a ETAPA 5 de novo.")
if (tem_cob && any(cob$cobertura > 150)) warning("Há cobertura acima de 150%: confira o arquivo.")

serie <- casos |>
  count(ano, tipo) |>
  complete(ano = anos, tipo, fill = list(n = 0))

fator <- if (tem_cob) max(serie$n) / max(c(cob$cobertura, 100)) else 1

fig_serie <- ggplot() +
  geom_col(data = serie, aes(x = ano, y = n, fill = tipo),
           position = position_dodge(width = 0.8), width = 0.75) +
  scale_fill_manual(values = c("HBV" = "#2166ac", "HBV+HDV" = "#b2182b"),
                    name = NULL) +
  scale_x_continuous(breaks = anos) +
  labs(x = "Year of notification") +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom", legend.box = "vertical",
        axis.text.x = element_text(angle = 45, hjust = 1))

if (tem_cob) {
  fig_serie <- fig_serie +
    geom_hline(yintercept = 95 * fator, linetype = "dotted", color = "grey50") +
    geom_line(data = cob, aes(x = ano, y = cobertura * fator,
                              linetype = indicador), linewidth = 0.8) +
    geom_point(data = cob, aes(x = ano, y = cobertura * fator,
                               shape = indicador), size = 2) +
    scale_linetype_manual(values = c("solid", "dashed"), name = NULL) +
    scale_shape_manual(values = c(16, 17), name = NULL) +
    scale_y_continuous(name = "Laboratory-confirmed cases (n)",
                       expand = expansion(mult = c(0, 0.05)),
                       sec.axis = sec_axis(~ . / fator,
                                           name = "Vaccine coverage (%)")) +
    guides(fill = guide_legend(order = 1, nrow = 1),
           linetype = guide_legend(order = 2, ncol = 1),
           shape = guide_legend(order = 2, ncol = 1))
} else {
  fig_serie <- fig_serie +
    scale_y_continuous(name = "Laboratory-confirmed cases (n)",
                       expand = expansion(mult = c(0, 0.05)))
}

fig_serie

ggsave(file.path(pasta_saida, "Figura_serie_casos_cobertura.tiff"), fig_serie,
       width = 18, height = 12, units = "cm", dpi = 300, compression = "lzw")
ggsave(file.path(pasta_saida, "Figura_serie_casos_cobertura.png"), fig_serie,
       width = 18, height = 12, units = "cm", dpi = 300)

# Tabela de apoio com os números da figura
tab_serie <- serie |> pivot_wider(names_from = tipo, values_from = n)
if (tem_cob) {
  tab_serie <- tab_serie |>
    left_join(cob |> pivot_wider(names_from = indicador, values_from = cobertura),
              by = "ano")
}
tab_serie |>
  write_excel_csv(file.path(pasta_saida, "serie_casos_cobertura.csv"))


# ---- ETAPA 6. Reprodutibilidade -----------------------------------

writeLines(capture.output(sessionInfo()), file.path(pasta_saida, "sessionInfo.txt"))
message("Concluído. Arquivos em: ", normalizePath(pasta_saida))
