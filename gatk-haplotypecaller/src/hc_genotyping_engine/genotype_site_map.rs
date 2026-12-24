/// L13-B: allele-map stage before PairHMM score / [`SiteReshape`] / finalize.
/// Owns `create_allele_mapper` + L9 full-pad indel retry. Orchestration still decides
/// *when* to map; mapper construction lives here.
pub(crate) struct SiteMap;

impl SiteMap {
}
