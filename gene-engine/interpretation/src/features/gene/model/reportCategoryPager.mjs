/** Use the existing ordered gene menu; never infer or wrap across report categories. */
export function reportCategoryPager(menu, currentPageIndex, totalPages) {
  if (!Array.isArray(menu) || menu.length < 2 || totalPages !== menu.length ||
      !Number.isInteger(currentPageIndex) || currentPageIndex < 1 || currentPageIndex > menu.length ||
      !menu.every(item => item && typeof item.url === 'string' && item.url.startsWith('/pagesGene/'))) {
    return { visible: false, previous: null, next: null }
  }
  return { visible: true, previous: menu[currentPageIndex - 2] || null, next: menu[currentPageIndex] || null }
}
