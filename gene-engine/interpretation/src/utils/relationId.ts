export function isValidRelationId(value: unknown): value is number {
  return typeof value === "number" && Number.isFinite(value) && value > 0;
}

export function getRequestOwnerId(value: unknown): number {
  const userId = Number(value);
  return Number.isFinite(userId) && userId > 0 ? userId : 0;
}

export function normalizeRelationId(value: unknown): number | null {
  if (typeof value === "string" && value.trim() === "") {
    return null;
  }

  const relationId = Number(value);
  return isValidRelationId(relationId) ? relationId : null;
}
