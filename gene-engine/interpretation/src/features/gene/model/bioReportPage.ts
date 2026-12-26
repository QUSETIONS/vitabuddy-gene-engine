import { getBioReportDisplayColor, getBioReportText } from './bioReportDisplayFields'
import { loadSourcePlan, primaryRows, selectionGroup } from './reportSourceSelection'
import { asFinalReportRow } from './finalReportDisplay'
import { memberPages } from '@/features/health/model/memberPageCache.mjs'
import { ref, computed, watch, getCurrentScope, onScopeDispose } from "vue";
import { asAssociationReportRow, type SparseMarkerGrade } from './geneAssociationDecision';
import { primeGeneV4CategoryContext } from './geneV4Review';
import { loadHereditaryListEvidence } from './hereditaryListEvidence';
import { geneV4RawRequestOptions, isGeneV4LocalReviewEnabled } from './geneV4LocalMode';
import { asReaderReportRow, isTechnicalGeneCategory } from "./geneReportReader";
import {
  getBioReportResultPublicListApi,
  isMergedCilantro,
  type BioReportResult,
} from "@/api/gene";
// No account access in the standalone package. Inject stores and resolveContext.
function useUserStore(): {token: string; userInfo: {userId: number}} {
  throw new Error("Inject userStore and resolveContext")
}
function useHealthMemberStore(): {selectedRelationId: number; resolveMember(id: number | null): Promise<{id: number} | null>} {
  throw new Error("Inject memberStore and resolveContext")
}
import { normalizeRelationId } from "@/utils/relationId";
import { formatGeneReportAnalysisForDisplay } from "@/utils/geneReportAnalysisDisplay";
import { showAppModal } from "@/utils/showAppModal";
import { getLocalVisualReportRows, isLocalVisualReportPreview } from './visualReportLocalPreview';

export {
  getBioReportText, getBioReportDisplayColor, getBioReportDisplayTitle,
  parseBioReportRawData, type BioReportRawData,
} from './bioReportDisplayFields'

export type BioReportPageOptions = {
  userId?: string;
  relationId?: string;
  visualPreview?: string;
};

export interface BioReportContext {
  userId: number | null;
  relationId: number | null;
}

/** 复用当前会话已确认的成员；报告接口仍自行校验归属。 */
export const resolveBioReportContext = async (
  options?: BioReportPageOptions,
): Promise<BioReportContext> => {
  const userStore = useUserStore();
  const queryRelationId = normalizeRelationId(options?.relationId);
  if (!userStore.token || (options?.relationId?.trim() && queryRelationId == null)) {
    return { userId: null, relationId: null };
  }
  const member = await useHealthMemberStore().resolveMember(queryRelationId);
  return { userId: userStore.userInfo?.userId ?? null, relationId: normalizeRelationId(member?.id) };
};

/** 生物报告接口无数据或空列表时的统一提示 */
export const BIO_REPORT_DATA_EMPTY_TEXT = "未检测到相关数据";

export const getBioReportGroupName = (
  item: Pick<BioReportResult, "parentTraitName" | "categoryName" | "reportType">,
  fallback = "未分组",
) => {
  return (
    (!isTechnicalGeneCategory(item.parentTraitName) ? getBioReportText(item.parentTraitName, "") : "") ||
    (!isTechnicalGeneCategory(item.categoryName) ? getBioReportText(item.categoryName, "") : "") ||
    getBioReportText(item.reportType, "") ||
    fallback
  );
};

export const getBioReportDisplayValue = (
  item: Pick<BioReportResult, "level" | "unit">,
  options?: {
    fallback?: string;
    includeUnit?: boolean;
  },
) => {
  const fallback = options?.fallback ?? "未提供";
  const levelText = getBioReportText(item.level, "");
  const unitText = getBioReportText(item.unit, "");
  if (!levelText) return fallback;
  if (options?.includeUnit === false || !unitText) return levelText;
  return `${levelText}${unitText}`;
};

const DIET_PREFERENCE_REPORT_TYPE = "饮食偏好";

/**
 * 饮食偏好不是疾病风险：保留后端的高/中/低分层含义，但换成用户可理解的偏好表述。
 * 其他报告类型仍原样展示后端等级。
 */
const getTraitTendencyDisplayText = (
  item: Pick<BioReportResult, "level"> & Partial<Pick<BioReportResult, "reportType" | "indexId" | "indexName" | "parentTraitName">>,
) => {
  const level = getBioReportText(item.level, "");
  if (!level || getBioReportText(item.reportType, "") !== DIET_PREFERENCE_REPORT_TYPE) {
    return level;
  }

  if (["高档", "中档", "低档", "暂不评级"].includes(level)) return level;
  const normalized = level.replace(/\s+/g, "").toLowerCase();
  if (
    /中高风险|中等风险|中度风险|中风险|风险中等|风险一般|中等|中度|适中|一般|^中$|^medium(?:risk)?$/.test(
      normalized,
    )
  ) {
    return "偏好中等";
  }
  if (
    /极低风险|很低风险|较低风险|低风险|风险较低|风险低|低度风险|极低|很低|较低|偏低|低倾向|^低$|^low(?:risk)?$/.test(
      normalized,
    )
  ) {
    return "偏好较低";
  }
  if (
    /极高风险|很高风险|较高风险|高风险|风险较高|风险高|极高|很高|较高|偏高|高倾向|^高$|^high(?:risk)?$/.test(
      normalized,
    )
  ) {
    return "偏好较高";
  }

  return level;
};

export const getBioReportSparseMarkerGrade = (item: { level?: string | null }): SparseMarkerGrade | undefined => {
  const marker = (item as typeof item & { sparseMarkerGrade?: SparseMarkerGrade }).sparseMarkerGrade;
  return marker?.band === item.level ? marker : undefined;
};

/** 列表右侧直接显示档位。 */
export const getBioReportLevelDisplayText = (
  item: Pick<BioReportResult, "level"> & Partial<Pick<BioReportResult, "reportType" | "indexId" | "indexName" | "parentTraitName" | "finalDisplay">>,
  fallback = "未提供",
) => item.finalDisplay ? item.finalDisplay.label || fallback : getTraitTendencyDisplayText(item) || fallback;

export const getBioReportLevelSortWeight = (level?: string | null) => {
  const text = getBioReportText(level, "");
  if (!text || /^(?:未检出差异|查看检测记录|查看位点结果|暂无有效结果)$/.test(text)) return 0;

  if (
    /极高|很高|较高|偏高|高|显著|明显|很强|较强|强|优势|优|佳|很大影响|大影响/.test(
      text,
    )
  ) {
    return 300;
  }

  if (/中等|中度|适中|一般|平均|正常|尚可|中/.test(text)) {
    return 200;
  }

  if (
    /极低|很低|较低|偏低|低|很弱|较弱|弱|不足|不明显|阴性|未检出|未检测到/.test(
      text,
    )
  ) {
    return 100;
  }

  return 0;
};

/** 高、中等级：红；低：绿；无法从 level 识别：灰 */
export const getBioReportLevelDotColor = (level?: string | null): string => {
  const exactBand = getBioReportText(level, "");
  if (exactBand === "低档") return "#20815f";
  if (exactBand === "正常") return "#20815f";
  if (exactBand === "中档") return "#9c6500";
  if (exactBand === "高档") return "#c53c3c";
  const w = getBioReportLevelSortWeight(level);
  if (w >= 200) return "#E53935";
  if (w === 100) return "#43A047";
  return "#BDBDBD";
};

/** Category dots share the detail grade-word palette, including food preferences. */
export const getBioReportDisplayDotColor = (
  item: Pick<BioReportResult, "level"> & Partial<Pick<BioReportResult, "reportType">>,
): string => {
  return getBioReportDisplayColor(item);
};

export const isBioReportLevelLow = (level?: string | null): boolean =>
  getBioReportLevelSortWeight(level) === 100;

export const openBioReportDetailPage = (item: Pick<BioReportResult, 'id' | 'reportType' | 'relationId'>): void => {
  uni.navigateTo({
    url: `/pagesGene/Detail/Detail?id=${encodeURIComponent(String(item.id))}&reportType=${encodeURIComponent(item.reportType || "")}&relationId=${encodeURIComponent(String(item.relationId ?? ""))}${item.id < 0 ? '&visualPreview=1' : ''}`,
  });
};

/**
 * 点击行展示解读：只要有有效 analysis 就弹窗，低风险也需要给用户反馈。
 */
export const openBioReportAnalysisModal = (
  item: Pick<
    BioReportResult,
    "level" | "analysis" | "indexName" | "parentTraitName"
  >,
): void => {
  const content = formatGeneReportAnalysisForDisplay(item.analysis);
  if (!content) return;
  const title =
    (item.indexName || "").trim() ||
    (item.parentTraitName || "").trim() ||
    "详细解读";
  showAppModal({
    title,
    content,
    showCancel: false,
    confirmText: "知道了",
  });
};

export const sortBioReportResultsByLevelDesc = <
  T extends Pick<BioReportResult, "level">,
>(
  rows: T[],
) => {
  const annotated = rows.map((row, index) => ({
    row,
    index,
    weight: getBioReportLevelSortWeight(row.level),
  }));

  if (!annotated.some((item) => item.weight > 0)) {
    return [...rows];
  }

  return annotated
    .sort((a, b) => b.weight - a.weight || a.index - b.index)
    .map((item) => item.row);
};

/** Second rows of the same project: same title, same model and always the same result. */
const DUPLICATE_ROW_IDS = new Set(["04fbe5dc04af87035f37", "50c690a94c22801bb92b"]);
const withoutDuplicates = <T extends { indexId?: string | null }>(rows: T[]) => rows.filter(row => !DUPLICATE_ROW_IDS.has(row.indexId ?? ""));

type BioReportLoadDeps = {
  userStore?: Pick<ReturnType<typeof useUserStore>, "token" | "userInfo">;
  memberStore?: Pick<ReturnType<typeof useHealthMemberStore>, "selectedRelationId">;
  resolveContext?: (options?: BioReportPageOptions) => Promise<BioReportContext>;
  fetchRows?: (userId: number, relationId: number, reportType: string, isCurrent: () => boolean) => Promise<BioReportResult[]>;
  readReportList?: typeof getBioReportResultPublicListApi;
};

/** 数据库存的是“运动基因”，页面文案保持“运动能力”。 */
export const resolveBioReportApiType = (reportType: string) =>
  reportType === "运动能力" ? "运动基因" : reportType;

export const useBioReportPageData = (reportType: string, deps: BioReportLoadDeps = {}) => {
  const apiReportType = resolveBioReportApiType(reportType);
  const userStore = deps.userStore ?? useUserStore();
  const memberStore = deps.memberStore ?? useHealthMemberStore();
  const resolveContext = deps.resolveContext ?? resolveBioReportContext;
  const readReportList = deps.readReportList ?? getBioReportResultPublicListApi;
  const fetchRows = deps.fetchRows ?? (async (userId, relationId, requestedType, isCurrent) => {
    const normalizedType = resolveBioReportApiType(requestedType);
    // Preserve the compact hereditary list and its per-item evidence requests.
    const rawOptions = normalizedType === "遗传性疾病" ? geneV4RawRequestOptions() : { includeRawData: true };
    const response = await readReportList({ userId, relationId, reportType: normalizedType, ...rawOptions });
    if (response.code !== 200 || !Array.isArray(response.data)) throw new Error("REPORT_READ_FAILED");
    const rows = withoutDuplicates(response.data);
    if (rows.some(row => row.userId !== userId || row.relationId !== relationId || resolveBioReportApiType(row.reportType || "") !== normalizedType)) {
      throw new Error("REPORT_UPDATED");
    }
    if (normalizedType === "遗传性疾病" && !rawOptions.includeRawData && isCurrent()) {
      return loadHereditaryListEvidence(rows, async id => {
        if (!isCurrent()) return null;
        const detail = await readReportList({ userId, relationId, reportType: normalizedType, id, includeRawData: true });
        if (detail.code !== 200 || !Array.isArray(detail.data)) throw new Error("REPORT_READ_FAILED");
        return detail.data[0] ?? null;
      });
    }
    return rows.filter(row => !isMergedCilantro(row));
  });
  const routeUserId = ref<number | null>(null);
  const routeRelationId = ref<number | null>(null);
  let requestedRelationId: string | undefined;
  const bioReportResults = ref<BioReportResult[]>([]);
  const pageLoading = ref(true);
  const loadFailed = ref(false);
  const localVisualPreview = ref(false);
  let generation = 0;
  let inFlightLoad: Promise<void> | null = null;
  let loaded = false;

  const initPageOptions = (options?: BioReportPageOptions) => {
    localVisualPreview.value = isLocalVisualReportPreview(options?.visualPreview);
    requestedRelationId = options?.relationId;
    if (localVisualPreview.value) {
      routeUserId.value = -1;
      routeRelationId.value = -1;
      return;
    }
    routeUserId.value = userStore.userInfo?.userId ?? null;
  };

  const loadBioReportResults = async () => {
    if (inFlightLoad) return inFlightLoad;
    if (loaded) return;
    const ticket = ++generation;
    const nextLoad = (async () => {
      pageLoading.value = true;
      loadFailed.value = false;
      try {
        if (localVisualPreview.value) {
          const rows = withoutDuplicates(await getLocalVisualReportRows(apiReportType)).map(asReaderReportRow).map(asAssociationReportRow);
          if (ticket === generation) {
            bioReportResults.value = rows;
            loaded = true;
          }
          return;
        }
        const context = await resolveContext({ relationId: requestedRelationId });
        if (ticket !== generation) return;
        if (context.userId == null || context.relationId == null) throw new Error("MEMBER_UNAVAILABLE");
        const cache = isGeneV4LocalReviewEnabled() || context.userId !== userStore.userInfo?.userId
          ? null : memberPages.open<BioReportResult[]>(userStore, context.relationId, 'category', apiReportType);
        if (cache?.fresh && cache.value) {
          routeUserId.value = context.userId;
          routeRelationId.value = context.relationId;
          bioReportResults.value = cache.value.slice();
          loaded = true;
          return;
        }
        const rows = await fetchRows(context.userId, context.relationId, apiReportType, () => ticket === generation);
        if (ticket !== generation) return;
        if (cache && !cache.valid()) throw new Error("REPORT_UPDATED");
        if (isGeneV4LocalReviewEnabled() && rows.length) primeGeneV4CategoryContext(rows[0], rows);
        routeUserId.value = context.userId;
        routeRelationId.value = context.relationId;
        const plan = !deps.fetchRows && !isGeneV4LocalReviewEnabled() && rows.some(selectionGroup)
          ? await loadSourcePlan(userStore, context.userId, context.relationId, readReportList).catch(() => []) : [];
        if (ticket !== generation) return;
        if (cache && !cache.valid()) throw new Error("REPORT_UPDATED");
        const display = primaryRows(rows, plan).map(row => asFinalReportRow(row));
        if (display.length) cache?.save(display);
        bioReportResults.value = display.slice();
        loaded = true;
      } catch {
        if (ticket !== generation) return;
        bioReportResults.value = [];
        loadFailed.value = true;
        console.warn(`[bio-report] ${reportType}报告读取失败`);
      } finally {
        if (ticket === generation) pageLoading.value = false;
      }
    })();
    inFlightLoad = nextLoad;
    try { await nextLoad; } finally { if (inFlightLoad === nextLoad) inFlightLoad = null; }
  };

  const invalidate = () => {
    generation += 1;
    inFlightLoad = null;
    loaded = false;
    bioReportResults.value = [];
    routeUserId.value = null;
    routeRelationId.value = null;
    loadFailed.value = false;
    pageLoading.value = false;
  };
  watch(() => memberStore.selectedRelationId, (next, previous) => {
    if (localVisualPreview.value || next === previous) return;
    const target = routeRelationId.value ?? normalizeRelationId(requestedRelationId);
    if (previous == null && (target == null || target === next)) return;
    invalidate();
    requestedRelationId = next == null ? undefined : String(next);
    if (next != null && userStore.token) void loadBioReportResults();
  }, { flush: 'sync' });
  watch(() => userStore.token, (next, previous) => {
    if (next === previous) return;
    invalidate();
    requestedRelationId = undefined;
    if (next && memberStore.selectedRelationId != null) void loadBioReportResults();
  }, { flush: 'sync' });
  if (getCurrentScope()) onScopeDispose(invalidate);

  const isBioReportEmpty = computed(() => !pageLoading.value && !loadFailed.value && bioReportResults.value.length === 0);
  return { routeUserId, routeRelationId, bioReportResults, pageLoading, loadFailed, isBioReportEmpty, initPageOptions, loadBioReportResults };
};
