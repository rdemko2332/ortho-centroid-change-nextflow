include { calculateCentroidDistanceStats as calculateOldCentroidDistanceStats } from './shared.nf'
include { calculateCentroidDistanceStats as calculateNewCentroidDistanceStats } from './shared.nf'

/**
* Combine the step-1 output (new core/peripheral centroids, already merged
* with untouched groups) with the unchanged residual centroids into one
* global group->rep map and one group-ID-headered fasta covering every
* group (core+peripheral+residual).
*/
process mergeCoreAndResidualCentroids {
  container 'veupathdb/orthofinder:1.9.97'

  publishDir "$params.outputDir", mode: 'copy'

  input:
    path newCoreBestReps
    path residualBestReps
    path fullProteome

  output:
    path 'newBestRepsFull.txt', emit: txt
    path 'newBestRepsFull.fasta', emit: fasta

  script:
    template 'mergeCoreAndResidualCentroids.bash'
}

process makeSeqToGroupMap {
  container 'veupathdb/orthofinder:1.9.97'

  input:
    path groupFile

  output:
    path 'seqToGroup.tsv'

  script:
    template 'makeSeqToGroupMap.bash'
}

/**
* For a batch of groups (core+peripheral+residual mixed), build a small
* per-batch diamond db from just that batch's centroids and blastp that
* batch's pooled member fastas against it -- one diamond call per batch
* rather than one per group.
*/
process distanceToOwnCentroidDiamond {
  container 'veupathdb/orthofinder:1.9.97'

  input:
    path fastas
    path newBestRepsFull
    val distanceEvalue
    val diamondOutputFields

  output:
    path 'batchHits.tsv'

  script:
    template 'distanceToOwnCentroidDiamond.bash'
}

process filterDistanceToOwnCentroidHits {
  container 'veupathdb/orthofinder:1.9.97'

  input:
    path batchHits
    path seqToGroup
    path newBestRepsFullTxt

  output:
    path 'batchDistances.tsv'

  script:
    template 'filterDistanceToOwnCentroidHits.bash'
}

/**
* Merge+sort the 418 batchDistances.tsv files (~9.58M rows total -- one per
* protein) at the file level via the shell `sort`, not through Nextflow's
* dataflow channels. splitText()+toSortedList()+flatMap, as used for the
* much smaller per-group merges elsewhere in this repo, routes one dataflow
* message per line; at this row count that stalls the pipeline for hours
* with no error (confirmed on the cluster run stuck for 5+ hours with zero
* task submissions after all upstream batches had already completed).
*/
process sortNewDistances {
  container 'veupathdb/orthofinder:1.9.97'

  publishDir "$params.outputDir", mode: 'copy'

  input:
    // Every filterDistanceToOwnCentroidHits batch emits an identically-named
    // batchDistances.tsv, so collect()-ing all 418 into this one task needs
    // stageAs to give each a unique staged name -- otherwise Nextflow aborts
    // with an input file name collision. The staged names don't matter to
    // sortMergeDistances.bash, which just sorts whatever it's given.
    path batchFiles, stageAs: 'batch_*.tsv'

  output:
    path 'newDistances.tsv'

  script:
    template 'sortMergeDistances.bash'
}

process flagProteinsByDistance {
  container 'veupathdb/orthofinder:1.9.97'

  publishDir "$params.outputDir", mode: 'copy'

  input:
    path newBestRepsFullTxt
    path groupsFile
    path blastFile
    val threshold

  output:
    path 'flaggedProteins.tsv'

  script:
    template 'flagProteinsByDistance.bash'
}

workflow distanceToCentroidWorkflow {
  take:
    newCoreBestReps       // step 1 output: group_id\tcentroid_id, all core/peripheral groups
    coreGroupFastas       // channel of core+peripheral per-group fasta paths
    residualGroupFastas   // channel of residual per-group fasta paths

  main:
    distanceBatchSize = params.distanceBatchSize as Integer

    merged = mergeCoreAndResidualCentroids(
        newCoreBestReps, file(params.residualBestReps), file(params.fullProteome))

    seqToGroup = makeSeqToGroupMap(file(params.fullGroupFile))

    allGroupFastas = coreGroupFastas.mix(residualGroupFastas)

    batchHits = distanceToOwnCentroidDiamond(
        allGroupFastas.collate(distanceBatchSize),
        merged.fasta.collect(),
        params.distanceEvalue,
        params.distanceDiamondOutputFields)

    batchDistances = filterDistanceToOwnCentroidHits(
        batchHits, seqToGroup.collect(), merged.txt.collect())

    // Determinism concern is the same as centroidRecompute.nf's, but at
    // ~9.58M rows (one per protein, not one per group) the line-level
    // splitText()/toSortedList() merge that works there stalls the pipeline
    // for hours -- see sortNewDistances above. Sort at the file level instead.
    newDistances = sortNewDistances(batchDistances.collect())

    // Old distance-to-(then-current)-centroid data already exists -- it's
    // exactly what intraGroupBlastFile.tsv/intraResidualGroupBlastFile.tsv
    // are, by construction (filterSimilaritiesByBestRepresentative.pl only
    // ever keeps rows whose subject is the group's mapped rep). No new
    // diamond work needed for the "old" side.
    oldDistances = Channel.fromPath(params.intraGroupBlastFile)
        .concat(Channel.fromPath(params.intraResidualGroupBlastFile))
        .collectFile(name: 'oldDistances.tsv', storeDir: params.outputDir)

    oldStats = calculateOldCentroidDistanceStats(oldDistances, file(params.fullGroupFile))
        .collectFile(name: 'oldDistanceStats.txt', storeDir: params.outputDir)

    newStats = calculateNewCentroidDistanceStats(newDistances, file(params.fullGroupFile))
        .collectFile(name: 'newDistanceStats.txt', storeDir: params.outputDir)

    flagged = flagProteinsByDistance(
        merged.txt, file(params.fullGroupFile), newDistances, params.distanceThreshold)

  emit:
    newBestRepsFullTxt = merged.txt
    newBestRepsFullFasta = merged.fasta
    seqToGroup
    newDistances
    oldStats
    newStats
    flagged
}
