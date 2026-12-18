/**
 * The "Send feedback" button and its dialog, shown only where the server takes
 * feedback (see services/telltale.ts). Built from telltale's
 * examples/web-react/FeedbackDialog with refgenie's own modal and fields.
 * refgenie has no sign-in, so the sender may leave a contact.
 */

import { useId, useState } from 'react';
import type { FormEvent } from 'react';
import { useToast } from '../../hooks/useToast';
import { sendFeedback, telltaleEnabled } from '../../services/telltale';
import { BaseModal } from './BaseModal';
import { FormField } from './FormField';

const CATEGORIES = [
  ['bug', 'Something is broken'],
  ['idea', 'Idea'],
  ['question', 'Question'],
  ['other', 'Other'],
] as const;
type Category = (typeof CATEGORIES)[number][0] | '';

/** telltale leaves the wording to the app: it rejects with the HTTP status. */
function whyNotSent(err: unknown): string {
  const status = (err as { status?: number } | null)?.status;
  // A server that does not take notes answers as for a path it does not have.
  if (status === 404 || status === 405) return 'This server does not take feedback.';
  if (status === 429) return 'Too many notes for now. Please try again later.';
  return 'That did not send. Please try again.';
}

export interface TelltaleFeedbackProps {
  label?: string;
  className?: string;
}

export function TelltaleFeedback({
  label = 'Send feedback',
  className = 'rg-btn rg-btn--bare',
}: TelltaleFeedbackProps) {
  const id = useId();
  const toast = useToast();
  const [open, setOpen] = useState(false);
  const [text, setText] = useState('');
  const [category, setCategory] = useState<Category>('');
  const [contact, setContact] = useState('');
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);

  if (!telltaleEnabled()) return null;

  const submit = async (event: FormEvent) => {
    event.preventDefault();
    if (busy || !text.trim()) return;
    setBusy(true);
    setError(null);
    try {
      await sendFeedback({
        text: text.trim(),
        category: category || undefined,
        contact: contact.trim() || undefined,
      });
      setText('');
      setCategory('');
      setContact('');
      setOpen(false);
      toast.success('Thanks, your note was sent.');
    } catch (err) {
      setError(whyNotSent(err));
    } finally {
      setBusy(false);
    }
  };

  return (
    <>
      <button
        type="button"
        className={className}
        aria-haspopup="dialog"
        onClick={() => {
          setError(null);
          setOpen(true);
        }}
      >
        {label}
      </button>
      <BaseModal
        isOpen={open}
        onClose={() => setOpen(false)}
        title="Send feedback"
        size="md"
      >
        <form className="flex flex-col gap-4" onSubmit={submit}>
          <FormField
            htmlFor={`${id}-text`}
            label="What went wrong, or what would help?"
            required
          >
            <textarea
              id={`${id}-text`}
              className="rg-field__input"
              rows={6}
              maxLength={4000}
              value={text}
              onChange={(event) => setText(event.target.value)}
            />
          </FormField>
          <FormField htmlFor={`${id}-category`} label="Type">
            <select
              id={`${id}-category`}
              className="rg-field__input"
              value={category}
              onChange={(event) => setCategory(event.target.value as Category)}
            >
              <option value="">Choose one</option>
              {CATEGORIES.map(([value, name]) => (
                <option key={value} value={value}>
                  {name}
                </option>
              ))}
            </select>
          </FormField>
          <FormField htmlFor={`${id}-contact`} label="How can we reach you?">
            <input
              id={`${id}-contact`}
              className="rg-field__input"
              type="text"
              maxLength={200}
              value={contact}
              onChange={(event) => setContact(event.target.value)}
            />
          </FormField>
          {error && (
            <p className="rg-field__error" role="alert">
              {error}
            </p>
          )}
          <BaseModal.Footer>
            <button type="button" className="rg-btn" onClick={() => setOpen(false)}>
              Cancel
            </button>
            <button
              type="submit"
              className="rg-btn rg-btn--primary"
              disabled={busy || !text.trim()}
            >
              {busy ? 'Sending…' : 'Send'}
            </button>
          </BaseModal.Footer>
        </form>
      </BaseModal>
    </>
  );
}
