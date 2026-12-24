"use strict";

// Keep links to sections that previously lived on the homepage.
const legacySections = new Map([
  ["installation-of-the-gact-package", "getting-started.html#install-gact"],
  ["installing-with-a-shared-or-locked-r-library", "getting-started.html#install-gact"],
  ["export-a-gwas-association-matrix", "analyses.html#export-association-matrices"],
  ["tutorials-for-downloading-and-installing-the-gact-database", "tutorials.html#prepare-a-dataset"],
  ["tutorials-for-various-types-of-genomic-analysis-using-the-gact-database", "tutorials.html#analyse-associations"],
  ["workshop-and-course-materials", "tutorials.html#workshops-and-benchmarks"],
  ["funding", "tutorials.html#funding"],
  ["references", "tutorials.html#references"],
  ["build-a-database-from-source-annotations", "database.html#build-a-database-from-source-annotations"],
  ["install-prepared-nygc-genotype-panels", "reference-data.html#install-prepared-nygc-genotype-panels"],
  ["rebuild-the-grch38-marker-backbone-from-igsr-inputs", "reference-data.html#rebuild-the-grch38-marker-backbone-from-igsr-inputs"],
  ["package-and-reuse-the-grch38-reference", "reference-data.html#package-and-reuse-the-grch38-reference"],
  ["rebuild-nygc-30-grch38-genotype-panels-from-vcfs", "reference-data.html#rebuild-nygc-30-grch38-genotype-panels-from-vcfs"],
  ["inspect-downloaded-gwas-files-before-ingestion", "gwas.html#prepare-a-new-recipe"],
  ["run-a-gwas-manifest", "gwas.html#prepare-a-new-recipe"],
  ["stage-a-pan-uk-biobank-batch-in-c", "gwas.html#prepare-a-new-recipe"],
  ["lift-grch37-gwas-positions-during-alignment", "reference-data.html#liftover"],
]);

const destination = legacySections.get(window.location.hash.slice(1));
if (destination) {
  window.location.replace(new URL("guide/" + destination, window.location.href).href);
}
