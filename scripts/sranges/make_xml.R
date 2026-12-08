# sRanges (stratigraphic ranges) runs in BEAST2 for the 24 bounds datasets of the main analyses: each song type is
# one range from its first to its last year, instead of two separate samples as in the RevBayes fossilized
# birth-death models. Same model as the RevBayes runs otherwise (relaxed clock with exponential branch rates,
# 5-state GTR + G, same priors, rho = 1, conditioned on the origin time). The tree priors, operators and priors are
# those of the RevBayes vs BEAST2 comparison (scripts/revbayes_beast2_comparison/beast2/make_xml.R), which this
# script reuses for the main datasets.
#
# Chain length grows with the number of taxa: 50 million states up to 24 taxa (as in the pilot), 100 million up to
# 37 and 200 million above; 5,000 samples are logged per run. The origin starts at twice the age of the oldest
# sample (at least 50), the only change from the comparison, where all datasets were younger than 50 years.
#
# Run from the project root:
#   Rscript scripts/sranges/make_xml.R
# then
#   bash scripts/sranges/run_sranges.sh <parallel runs>

out_dir <- "./scripts/sranges/xml"
log_dir <- "output/sranges"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

files <- list.files("./data/processed/nexus", "_bounds_.*_alignment[.]nex$")
for (f in files) {
  parts <- strsplit(sub("_alignment[.]nex$", "", f), "_")[[1]]
  lek <- parts[1]; alignment <- parts[2]; historical <- parts[4]
  nex <- readLines(file.path("./data/processed/nexus", f))
  rows <- strsplit(grep("\t", nex, value = TRUE), "\t")
  seqs <- setNames(sapply(rows, `[`, 2), sapply(rows, `[`, 1))
  tax <- read.delim(file.path("./data/processed/taxa", paste0(lek, "_bounds_", historical, "_taxa.tsv")))
  stopifnot(setequal(tax$taxon, names(seqs)), all(tax$min_age == tax$max_age))
  ages <- setNames(tax$min_age, tax$taxon)[names(seqs)]
  type <- sub("-[0-9]{4}$", "", names(seqs))
  year <- as.numeric(sub("^.*-", "", names(seqs)))
  n <- length(seqs)
  chain <- if (n <= 24) 5e7 else if (n <= 37) 1e8 else 2e8
  log_every <- chain / 5000
  origin_init <- max(50, 2 * max(ages))   # starting origin, older than any starting tree
  lek_id <- paste(lek, alignment, historical, "bounds", sep = "_")
  suffix <- ""
  taxa_xml <- paste0('      <taxon id="', names(seqs), '" spec="Taxon"/>', collapse = "\n")
  dates <- paste0(names(seqs), "=", ages, collapse = ",")
  seq_xml <- paste0('    <sequence taxon="', names(seqs), '" totalcount="5" value="', seqs, '"/>', collapse = "\n")
  n_branches <- 2 * length(seqs) - 2

  ranges <- do.call(rbind, lapply(split(names(seqs), type), function(x) {
    y <- as.numeric(sub("^.*-", "", x))
    data.frame(type = sub("-[0-9]{4}$", "", x[1]), first = x[which.min(y)], last = x[which.max(y)])
  }))
  range_xml <- paste0('          <stratigraphicRange id="range_', ranges$type, '" spec="sr.evolution.sranges.StratigraphicRange" firstOccurrence="@',
                      ranges$first, '" lastOccurrence="@', ranges$last, '"/>', collapse = "\n")
  range_ref <- paste0('      <stratigraphicRange idref="range_', ranges$type, '"/>', collapse = "\n")

  write_xml <- function(prior) {
    id <- paste0(lek_id, "_", prior)
    sr <- prior == "SR"

    tree <- if (sr) sprintf('      <tree id="tree" spec="sr.evolution.tree.SRTree" nodetype="sr.evolution.tree.SRNode" name="stateNode">
          <trait id="dates" spec="beast.base.evolution.tree.TraitSet" traitname="date-backward" value="%s">
            <taxa idref="taxonSet"/>
          </trait>
          <taxonset idref="taxonSet"/>
  %s
        </tree>', dates, range_xml) else sprintf('      <tree id="tree" spec="beast.base.evolution.tree.Tree" name="stateNode">
          <trait id="dates" spec="beast.base.evolution.tree.TraitSet" traitname="date-backward" value="%s">
            <taxa idref="taxonSet"/>
          </trait>
          <taxonset idref="taxonSet"/>
        </tree>', dates)

    init <- if (sr) sprintf('    <init estimate="false" id="startTree" initial="@tree" spec="sr.evolution.tree.RandomSRangeTree" nodetype="sr.evolution.tree.SRNode" taxonset="@taxonSet">
        <populationModel spec="beast.base.evolution.tree.coalescent.ConstantPopulation"><parameter name="popSize">1.0</parameter></populationModel>
  %s
      </init>', range_ref) else '    <init estimate="false" id="startTree" initial="@tree" spec="beast.base.evolution.tree.coalescent.RandomTree" taxonset="@taxonSet">
        <populationModel spec="beast.base.evolution.tree.coalescent.ConstantPopulation"><parameter name="popSize">1.0</parameter></populationModel>
      </init>'

    prior_spec <- if (sr) "sr.speciation.SRangesBirthDeathModel" else "sa.evolution.speciation.SABirthDeathModel"

    # sRanges: LeftRightChildSwap changes the orientation (which child continues the parent lineage), which is part
    # of the sRanges tree, and SRLeafToSampledAncestorJump moves a single-occurrence range between tip and sampled
    # ancestor (as LeafToSampledAncestorJump does for SA). Without them only SRWilsonBalding changes either.
    tree_ops <- if (sr) '    <operator spec="sr.evolution.operators.SRWilsonBalding" tree="@tree" weight="20"/>
      <operator spec="sr.evolution.operators.LeftRightChildSwap" tree="@tree" weight="10"/>
      <operator spec="sr.evolution.operators.SRLeafToSampledAncestorJump" tree="@tree" weight="10"/>
      <operator spec="sa.evolution.operators.SAUniform" tree="@tree" weight="20"/>
      <operator spec="sa.evolution.operators.SAScaleOperator" scaleFactor="0.95" tree="@tree" weight="10"/>
      <operator spec="sa.evolution.operators.SAScaleOperator" scaleFactor="0.95" rootOnly="true" tree="@tree" weight="5"/>' else '    <operator spec="sa.evolution.operators.LeafToSampledAncestorJump" tree="@tree" weight="10"/>
      <operator spec="sa.evolution.operators.SAWilsonBalding" tree="@tree" weight="10"/>
      <operator spec="sa.evolution.operators.SAExchange" isNarrow="false" tree="@tree" weight="10"/>
      <operator spec="sa.evolution.operators.SAExchange" tree="@tree" weight="10"/>
      <operator spec="sa.evolution.operators.SAUniform" tree="@tree" weight="20"/>
      <operator spec="sa.evolution.operators.SAScaleOperator" scaleFactor="0.95" tree="@tree" weight="10"/>
      <operator spec="sa.evolution.operators.SAScaleOperator" scaleFactor="0.95" rootOnly="true" tree="@tree" weight="5"/>'

    sa_log <- if (sr) "" else '      <log spec="sa.evolution.tree.SampledAncestorLogger" tree="@tree"/>'

    xml <- sprintf('<?xml version="1.0" encoding="UTF-8" standalone="no"?>
  <beast version="2.7" namespace="beast.base.core:beast.base.inference:beast.base.evolution.alignment:beast.base.evolution.tree:beast.base.evolution.sitemodel:beast.base.evolution.substitutionmodel:beast.base.evolution.likelihood:beast.base.inference.operator:beast.base.evolution.operator">

    <data id="song" spec="beast.base.evolution.alignment.Alignment" dataType="user defined">
      <userDataType spec="beast.base.evolution.datatype.UserDataType" codelength="1" states="5" codeMap="D=0,F=1,P=2,S=3,U=4,-=0 1 2 3 4,?=0 1 2 3 4"/>
  %s
    </data>

    <taxonset id="taxonSet" spec="beast.base.evolution.alignment.TaxonSet">
  %s
    </taxonset>

    <run id="mcmc" spec="MCMC" chainLength="%.0f">
      <state id="state" storeEvery="%.0f">
  %s
        <parameter id="origin" name="stateNode" lower="0.0" upper="1000.0">%.1f</parameter>
        <parameter id="birth" name="stateNode" lower="0.0">0.1</parameter>
        <parameter id="death" name="stateNode" lower="0.0">0.05</parameter>
        <parameter id="psi" name="stateNode" lower="0.0">0.1</parameter>
        <parameter id="clockMean" name="stateNode" lower="0.0">0.1</parameter>
        <stateNode id="rateCategories" spec="parameter.IntegerParameter" dimension="%d">1</stateNode>
        <parameter id="alpha" name="stateNode" lower="0.0">1.0</parameter>
        <parameter id="er" name="stateNode" lower="0.0" upper="1.0" dimension="10">0.1</parameter>
        <parameter id="sf" name="stateNode" lower="0.0" upper="1.0" dimension="5">0.2</parameter>
      </state>

  %s

      <distribution id="posterior" spec="CompoundDistribution">
        <distribution id="prior" spec="CompoundDistribution">
          <distribution id="treePrior" spec="%s" tree="@tree" origin="@origin" birthRate="@birth" deathRate="@death" samplingRate="@psi" conditionOnSampling="false" conditionOnRhoSampling="false">
            <parameter estimate="false" name="removalProbability" lower="0.0" upper="1.0">0.0</parameter>
            <parameter estimate="false" name="rho" lower="0.0" upper="1.0">1.0</parameter>
          </distribution>
          <distribution spec="beast.base.inference.distribution.Prior" x="@origin"><distr spec="beast.base.inference.distribution.Uniform" lower="0.0" upper="1000.0"/></distribution>
          <distribution spec="beast.base.inference.distribution.Prior" x="@birth"><distr spec="beast.base.inference.distribution.Exponential" mean="0.1"/></distribution>
          <distribution spec="beast.base.inference.distribution.Prior" x="@death"><distr spec="beast.base.inference.distribution.Exponential" mean="0.1"/></distribution>
          <distribution spec="beast.base.inference.distribution.Prior" x="@psi"><distr spec="beast.base.inference.distribution.Exponential" mean="0.1"/></distribution>
          <distribution spec="beast.base.inference.distribution.Prior" x="@clockMean"><distr spec="beast.base.inference.distribution.Exponential" mean="0.1"/></distribution>
          <distribution spec="beast.base.inference.distribution.Prior" x="@alpha"><distr spec="beast.base.inference.distribution.Exponential" mean="1.0"/></distribution>
          <distribution spec="beast.base.inference.distribution.Prior" x="@er"><distr spec="beast.base.inference.distribution.Dirichlet" alpha="1 1 1 1 1 1 1 1 1 1"/></distribution>
          <distribution spec="beast.base.inference.distribution.Prior" x="@sf"><distr spec="beast.base.inference.distribution.Dirichlet" alpha="1 1 1 1 1"/></distribution>
        </distribution>
        <distribution id="likelihood" spec="TreeLikelihood" data="@song" tree="@tree">
          <siteModel id="siteModel" spec="SiteModel" gammaCategoryCount="4" shape="@alpha">
            <substModel id="gtr" spec="beastclassic.evolution.substitutionmodel.SVSGeneralSubstitutionModel" symmetric="true" rates="@er">
              <rateIndicator spec="parameter.BooleanParameter" estimate="false" dimension="10">true</rateIndicator>
              <frequencies spec="Frequencies" frequencies="@sf"/>
            </substModel>
          </siteModel>
          <branchRateModel id="clock" spec="beast.base.evolution.branchratemodel.UCRelaxedClockModel" clock.rate="@clockMean" rateCategories="@rateCategories" tree="@tree">
            <distr spec="beast.base.inference.distribution.Exponential" mean="1.0"/>
          </branchRateModel>
        </distribution>
      </distribution>

  %s
      <operator spec="ScaleOperator" parameter="@origin" scaleFactor="0.75" weight="5"/>
      <operator spec="ScaleOperator" parameter="@birth" scaleFactor="0.75" weight="5"/>
      <operator spec="ScaleOperator" parameter="@death" scaleFactor="0.75" weight="5"/>
      <operator spec="ScaleOperator" parameter="@psi" scaleFactor="0.75" weight="5"/>
      <operator spec="ScaleOperator" parameter="@clockMean" scaleFactor="0.75" weight="5"/>
      <operator spec="ScaleOperator" parameter="@alpha" scaleFactor="0.75" weight="5"/>
      <operator spec="DeltaExchangeOperator" parameter="@er" delta="0.05" weight="20"/>
      <operator spec="DeltaExchangeOperator" parameter="@sf" delta="0.05" weight="20"/>
      <operator spec="IntRandomWalkOperator" parameter="@rateCategories" windowSize="1" weight="10"/>
      <operator spec="SwapOperator" intparameter="@rateCategories" weight="10"/>
      <operator spec="UniformOperator" parameter="@rateCategories" weight="10"/>

      <logger id="tracelog" fileName="%s/%s.$(seed).log" logEvery="%.0f" model="@posterior" sanitiseHeaders="true" sort="smart">
        <log idref="posterior"/>
        <log idref="likelihood"/>
        <log idref="prior"/>
        <log idref="origin"/>
        <log idref="birth"/>
        <log idref="death"/>
        <log idref="psi"/>
        <log idref="clockMean"/>
        <log idref="alpha"/>
        <log idref="er"/>
        <log idref="sf"/>
        <log spec="beast.base.evolution.tree.TreeStatLogger" tree="@tree"/>
  %s
      </logger>
      <logger id="treelog" fileName="%s/%s.$(seed).trees" logEvery="%.0f" mode="tree">
        <log spec="beast.base.evolution.TreeWithMetaDataLogger" tree="@tree" branchratemodel="@clock"/>
      </logger>
      <logger id="screenlog" logEvery="%.0f"><log idref="posterior"/><log idref="likelihood"/></logger>
    </run>
  </beast>
  ', seq_xml, taxa_xml, chain, log_every, tree, origin_init, n_branches, init, prior_spec, tree_ops,
       log_dir, id, log_every, sa_log, log_dir, id, log_every, max(log_every, chain / 20))
    writeLines(xml, file.path(out_dir, paste0(id, ".xml")))
    cat("wrote", id, "\n")
  }

  write_xml("SR")
}
