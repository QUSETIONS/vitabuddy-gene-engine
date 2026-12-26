export function reportCategoryPager<T extends { url?: string }>(menu: readonly T[] | undefined, currentPageIndex: number | undefined, totalPages: number | undefined): {
  visible: boolean; previous: T | null; next: T | null
}
