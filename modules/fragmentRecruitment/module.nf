include { wMashScreenFile ; wMashScreenList } from './mashScreen'
include { wFragmentRecruitmentFile as wFragmentRecruitmentFileFrhit } from './frhit'


workflow wFragmentRecruitmentFile {
  wMashScreenFile()
  if (params.steps.fragmentRecruitment.containsKey("frhit")) {
    wFragmentRecruitmentFile(Channel.fromPath(params?.steps?.fragmentRecruitment?.frhit?.samples), Channel.fromPath(params?.steps?.fragmentRecruitment?.frhit?.genomes))
  }
}


workflow wFragmentRecruitmentList {
  take:
  pairedReads
  ontReads
  medianQuality
  hybridReads           // [SAMPLE, ONT_READS, ILLUMINA_READS]
  hybridMedianQuality   // [SAMPLE, MEDIAN_QUALITY]

  main:
  wMashScreenList(pairedReads, ontReads, medianQuality, hybridReads, hybridMedianQuality)

  emit:
  binsStats = wMashScreenList.out.binsStats
  foundGenomesPerSample = wMashScreenList.out.foundGenomesPerSample
  foundGenomesSeperated = wMashScreenList.out.foundGenomesSeperated
  genomeContigMapping = wMashScreenList.out.genomeContigMapping
  contigCoverage = wMashScreenList.out.contigCoverage
}
