export const isGeneReportReadyStatus = (status?: number | null): boolean => {
  return status === 2 || status === 3 || status === 4
}
